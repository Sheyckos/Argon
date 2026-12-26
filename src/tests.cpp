// Headless checks of the core idea: edit a part, and mesh, seams and UVs must follow with no manual fixes.
// Usage: argon_tests [fuzzIterations] [seed]
#include "camera.h"
#include "color.h"
#include "mesher.h"
#include "shading.h"
#include "matpreview.h"
#include "detail.h"
#include "layout.h"
#include <Poly_Triangulation.hxx>
#include <BRepMesh_IncrementalMesh.hxx>
#include <BRepAlgoAPI_Section.hxx>
#include <BRepCheck_Analyzer.hxx>
#include <TopTools_IndexedMapOfShape.hxx>
#include <BRepAlgoAPI_Fuse.hxx>
#include <BRepBuilderAPI_MakeVertex.hxx>
#include <BRep_Builder.hxx>
#include <BRepTools.hxx>
#include <TopoDS_Compound.hxx>
#include <BRepExtrema_DistShapeShape.hxx>
#include <BRepAlgoAPI_Common.hxx>
#include <BRepGProp.hxx>
#include <BRepGProp_Domain.hxx>
#include <BRepGProp_Face.hxx>
#include <BRepGProp_Vinert.hxx>
#include "patch.h"
#include <BRepAdaptor_Curve.hxx>
#include <BRepAlgoAPI_Cut.hxx>
#include <BRepBuilderAPI_MakeFace.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeSphere.hxx>
#include <Geom_SphericalSurface.hxx>
#include <GCPnts_AbscissaPoint.hxx>
#include <TopExp.hxx>
#include <TopTools_IndexedDataMapOfShapeListOfShape.hxx>
#include <BRepBndLib.hxx>
#include <BRepAdaptor_Surface.hxx>
#include <Bnd_Box.hxx>
#include <BRep_Tool.hxx>
#include <GeomAPI_ProjectPointOnSurf.hxx>
#include <BRepClass_FaceClassifier.hxx>
#include <Geom_Surface.hxx>
#include <TopExp_Explorer.hxx>
#include <TopoDS.hxx>
#include <GProp_GProps.hxx>
#include <chrono>
#include <cstdio>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <map>
#include <random>
#include <set>
#include <sstream>

using namespace anvil;

// The sketch-made shapes the tests build on (Argon has no primitives): adds one to the part, sized as the old
// primitives were. Block: a, b, c its sizes. Cylinder: a radius, b height. Cone: a, b radii, c height. Sphere: a radius.
// Torus: a ring radius, b tube radius.
enum class Shape { Block, Cylinder, Cone, Sphere, Torus };
static Feature& prim(Part& p, const std::string& id, Shape k, Op op, double x, double y, double z, double a, double b = 1, double c = 1, double tiltDeg = 0) {
    switch (k) {
    case Shape::Block: return addBlock(p, id, op, x, y, z, a, b, c);
    case Shape::Cylinder: return addCylinderShape(p, id, op, x, y, z, a, b, tiltDeg);
    case Shape::Cone: return addConeShape(p, id, op, x, y, z, a, b, c, tiltDeg);
    case Shape::Sphere: return addSphereShape(p, id, op, x, y, z, a);
    default: return addTorusShape(p, id, op, x, y, z, a, b, tiltDeg);
    }
}
// A face of one of them by what it is ("top", "bottom", "wall", "front"...): see shapeFace.
static std::string face(const Part& p, const std::string& id, const std::string& role) { return shapeFace(p, id, role); }
static Feature blend(const std::string& id, Kind k, double size, std::vector<EdgeRef> edges);
struct Out;
static void polyCount(const Out& o, const std::string& root, int& quads, int& tris);
static void spaceTests();

static int g_pass = 0, g_fail = 0;
static std::string g_outDir = "samples";
static void check(bool ok, const std::string& what) {
    if (ok) { ++g_pass; return; }
    ++g_fail;
    std::printf("  FAIL: %s\n", what.c_str());
}

// The tests' usual part: a 2 x 2 x 2 block "cube1", a cylinder "cylinder1" standing on it, and a cone "cone1" on top.
// The options move and size them, as tests used to by editing the primitives' fields.
struct StackOptions {
    double cubeX = 2, cubeY = 2, cubeZ = 2;
    double cylX = 0, cylY = 0, cylZ = 2, cylR = 0.6, cylH = 1.5, cylTilt = 0;
    Op cylOp = Op::Union;
    double coneX = 0, coneY = 0, coneZ = 3.5, coneR1 = 0.6, coneR2 = 0, coneH = 1, coneTilt = 0;
    bool cone = true;
};
static Part stack(const StackOptions& o = {}) {
    Part p;
    prim(p, "cube1", Shape::Block, Op::Base, 0, 0, 0, o.cubeX, o.cubeY, o.cubeZ);
    prim(p, "cylinder1", Shape::Cylinder, o.cylOp, o.cylX, o.cylY, o.cylZ, o.cylR, o.cylH, 1, o.cylTilt);
    if (o.cone) prim(p, "cone1", Shape::Cone, Op::Union, o.coneX, o.coneY, o.coneZ, o.coneR1, o.coneR2, o.coneH, o.coneTilt);
    return p;
}
static Feature* feat(Part& p, const std::string& id) { for (auto& f : p.features) if (f.id == id) return &f; return nullptr; }
static Sketch* sketchOf(Part& p, const std::string& id) { for (auto& s : p.sketches) if (s.id == id + "_sketch") return &s; return nullptr; }

// A block with a second block on top, for rolling back past the second.
static Part makeRollbackPart() {
    Part p;
    prim(p, "box1", Shape::Block, Op::Base, 0, 0, 0, 2, 2, 2);
    prim(p, "box2", Shape::Block, Op::Union, 0, 0, 2, 1, 1, 1);
    return p;
}
// Patterns add all their copies in one boolean; built one copy at a time instead, a part with a pattern must come out
// the same: the same outcome, volume, faces and face names. Counted over every part the tests build, checked at the end.
static int g_patternParts = 0, g_patternDiffers = 0, g_patternMeshDiffers = 0;
static void dumpPart(const Part& p, const std::string& category);
static void comparePatternBatch(const Part& p, const Build& batched) {
    bool has = false;
    for (const Feature& f : p.features) if (f.kind == Kind::LinearPattern || f.kind == Kind::CircularPattern || f.kind == Kind::Mirror) has = true;
    if (!has) return;
    ++g_patternParts;
    g_patternsOneByOne = true;
    Build single = rebuild(p);
    g_patternsOneByOne = false;
    auto volume = [](const Build& b) { GProp_GProps g; if (!b.shape.IsNull()) BRepGProp::VolumeProperties(b.shape, g); return g.Mass(); };
    auto roots = [](const Build& b) { std::vector<std::string> r; for (const FaceRec& f : b.faces) r.push_back(f.root); std::sort(r.begin(), r.end()); return r; };
    bool same = batched.ok == single.ok;
    if (same && batched.ok) {
        const double a = volume(batched), c = volume(single);
        same = std::abs(a - c) <= 1e-6 * std::max(std::abs(c), 1e-12) && batched.faces.size() == single.faces.size() && roots(batched) == roots(single);
        if (same) {
            const GameMesh a = buildMesh(p, batched), c = buildMesh(p, single);
            if (meshHash(a) != meshHash(c)) {
                ++g_patternMeshDiffers;
                std::vector<std::string> ia, ic;
                for (const FaceRec& f : batched.faces) ia.push_back(f.id);
                for (const FaceRec& f : single.faces) ic.push_back(f.id);
                std::sort(ia.begin(), ia.end()); std::sort(ic.begin(), ic.end());
                std::printf("    same shape, other mesh: %zu / %zu verts, %zu / %zu polys, face ids %s, order %s\n", a.verts.size(), c.verts.size(), a.polys.size(), c.polys.size(),
                            ia == ic ? "same" : "differ", [&] { for (size_t i = 0; i < batched.faces.size(); ++i) if (batched.faces[i].id != single.faces[i].id) return "differs"; return "same"; }());
                for (size_t i = 0; i < ia.size() && i < ic.size(); ++i) if (ia[i] != ic[i]) { std::printf("      first different id: %s / %s\n", ia[i].c_str(), ic[i].c_str()); break; }
                // Which faces' polygons stand elsewhere, whatever the order of the vertices (to the tenth of a millimeter).
                auto corners = [](const GameMesh& g) {
                    std::map<std::string, std::vector<std::array<long long, 3>>> r;
                    for (const Poly& poly : g.polys)
                        for (uint32_t v : poly.v) r[g.faces[poly.face].id].push_back({std::llround(g.verts[v].p[0] * 1e4), std::llround(g.verts[v].p[1] * 1e4), std::llround(g.verts[v].p[2] * 1e4)});
                    for (auto& [id, list] : r) std::sort(list.begin(), list.end());
                    return r;
                };
                const auto ca = corners(a), cc = corners(c);
                int moved = 0;
                std::string first;
                auto area = [](const Build& b, const std::string& id) { double s = 0; for (const FaceRec& f : b.faces) if (f.id == id) { GProp_GProps g; BRepGProp::SurfaceProperties(f.face, g); s += g.Mass(); } return s; };
                for (const auto& [id, list] : ca) {
                    auto it = cc.find(id);
                    if (it != cc.end() && it->second == list) continue;
                    char text[96];
                    std::snprintf(text, sizeof text, " (%zu / %zu corners, area %.6g / %.6g)", list.size(), it == cc.end() ? (size_t)0 : it->second.size(), area(batched, id), area(single, id));
                    if (moved++ < 3) first += (first.empty() ? "" : "; ") + id + text;
                }
                std::printf("      %d faces' polygons stand elsewhere%s\n", moved, moved ? (": " + first).c_str() : "");
                if (a.verts.size() == c.verts.size()) {
                    double dp = 0, duvPx = 0;
                    for (size_t i = 0; i < a.verts.size(); ++i)
                        for (int k = 0; k < 3; ++k) dp = std::max(dp, std::abs(a.verts[i].p[k] - c.verts[i].p[k]));
                    for (size_t i = 0; i < a.verts.size(); ++i)
                        for (int k = 0; k < 2; ++k) duvPx = std::max(duvPx, std::abs(a.verts[i].uv[k] - c.verts[i].uv[k]) * a.atlas);
                    {
                    std::printf("      largest vertex move %.3g m, largest UV move %.3g px of a %d px atlas\n", dp, duvPx, a.atlas);
                    double dn = 0;
                    for (size_t i = 0; i < a.verts.size(); ++i) for (int k = 0; k < 3; ++k) dn = std::max(dn, std::abs(a.verts[i].n[k] - c.verts[i].n[k]));
                    size_t polyDiff = 0, edgeDiff = 0;
                    for (size_t i = 0; i < a.polys.size() && i < c.polys.size(); ++i) if (a.polys[i].v != c.polys[i].v || a.polys[i].face != c.polys[i].face) ++polyDiff;
                    for (size_t i = 0; i < a.edges.size() && i < c.edges.size(); ++i) if (a.edges[i].key != c.edges[i].key || a.edges[i].seam != c.edges[i].seam) ++edgeDiff;
                    std::printf("      normals up to %.3g apart, %zu polys differ, %zu / %zu edges, %zu differ by key or seam\n", dn, polyDiff, a.edges.size(), c.edges.size(), edgeDiff);
                }
                }
                dumpPart(p, "pattern_mesh");
            }
        }
    }
    if (!same) {
        ++g_patternDiffers;
        std::printf("    pattern batch differs: %s / %s, %zu / %zu faces, volume %.9g / %.9g\n", batched.ok ? "ok" : batched.error.c_str(), single.ok ? "ok" : single.error.c_str(), batched.faces.size(), single.faces.size(), volume(batched), volume(single));
        const std::vector<std::string> ra = roots(batched), rc = roots(single);
        for (size_t i = 0; i < ra.size() && i < rc.size(); ++i) if (ra[i] != rc[i]) { std::printf("      first different name: %s / %s\n", ra[i].c_str(), rc[i].c_str()); break; }
        dumpPart(p, "pattern_batch");
    }
}
struct Out { Build b; GameMesh m; MeshCheck c; };
// All there is to a build, to the last digit: its shape, its faces' names, its warnings.
static std::string everyDigit(const Build& b) {
    std::ostringstream all;
    if (b.ok) BRepTools::Write(b.shape, all, false, false, TopTools_FormatVersion_CURRENT);
    for (const FaceRec& r : b.faces) all << r.id << '|' << r.root << '|' << r.feature << '\n';
    for (const Issue& w : b.issues) all << (int)w.sev << w.msg << '\n';
    return all.str();
}
static Out make(const Part& p) {
    Out o;
    o.b = rebuild(p);
    comparePatternBatch(p, o.b);
    if (o.b.ok) { o.m = buildMesh(p, o.b); if (o.m.ok) o.c = checkMesh(p, o.m); }
    return o;
}
static const FaceStat* face(const Out& o, const std::string& id) { for (const auto& f : o.m.faces) if (f.id == id) return &f; return nullptr; }
static int rootTris(const Out& o, const std::string& root) { int n = 0; for (const auto& f : o.m.faces) if (f.root == root) n += f.tris; return n; }
static bool hasRoot(const Out& o, const std::string& root) { for (const auto& f : o.m.faces) if (f.root == root) return true; return false; }
static std::string issuesText(const Out& o) { std::string s; for (const auto& i : o.b.issues) s += i.msg + "; "; for (const auto& i : o.m.issues) s += i.msg + "; "; return s; }
static bool anyIssue(const Out& o, const std::string& text) { return issuesText(o).find(text) != std::string::npos; }

static void healthy(const Out& o, const std::string& name) {
    if (!o.b.ok) { check(false, name + ": rebuild failed: " + o.b.error); return; }
    if (!o.m.ok) { check(false, name + ": mesh failed: " + issuesText(o)); return; }
    char buf[256];
    std::snprintf(buf, sizeof(buf), "%s: open=%d nonmanifold=%d flipped=%d uvOverlap=%d islandOverlap=%d density=%.4f vol=%.4f", name.c_str(),
                  o.c.openEdges, o.c.nonManifoldEdges, o.c.flippedEdges, o.c.uvOverlaps, o.c.islandOverlaps, o.c.maxDensityError, o.c.volume);
    check(o.c.closed(), std::string(buf) + " (not watertight)");
    check(o.c.uvOverlaps == 0 && o.c.islandOverlaps == 0, std::string(buf) + " (UV overlap)");
    check(o.c.maxDensityError < 0.08, std::string(buf) + " (UV density)");
    check(o.c.volume > 0, std::string(buf) + " (inside out)");
}

// Quad layout v4's UVs: none over another, at the part's density, every face with quads named. Prints them unless checking.
static void layoutUvs(const Part& p, const GameMesh& m, const std::string& name, bool checking) {
    const MeshCheck c = checkMesh(p, m);
    double stretch = 0;
    std::string where;
    for (const FaceStat& f : m.faces) if (f.stretch > stretch) { stretch = f.stretch; where = f.id; }
    char buf[400];
    std::snprintf(buf, sizeof(buf), "layout v4 UVs: %s: %zu islands, atlas %d, %d overlaps, %d islands touching, density off %.4f, stretch %.2f on %s, %d flipped %s", name.c_str(), m.islands.size(), m.atlas,
                  c.uvOverlaps, c.islandOverlaps, c.maxDensityError, stretch, where.c_str(), c.flippedEdges, c.overlapSample.c_str());
    if (!checking) { std::printf("    %s\n", buf); return; }
    check(m.ok && m.atlas > 0 && !m.islands.empty() && c.uvOverlaps == 0 && c.islandOverlaps == 0, buf);
    check(c.closed() && c.volume > 0, std::string(buf) + " (not watertight)");
    check(c.maxDensityError < 0.08, std::string(buf) + " (UV density)");
}

static void variableTests() {
    // Dragged from 1 to 5, a fillet's size was saved as 5.0000000000000036, and another as 4.900000000000004.
    check(draggedValue(1, 40, 0.1) == 5 && draggedValue(5.0000000000000036, -1, 0.1) == 4.9 && draggedValue(4.900000000000004, 1, 0.1) == 5 &&
          draggedValue(9.599999999999993, 1, 0.1) == 9.7 && draggedValue(2.35, 0, 0.1) == 2.35 && draggedValue(1, 7, 0.05) == 1.35 && draggedValue(30, 3, 0.5) == 31.5, "a dragged value lands on clean decimals");
    bool clean = true;
    for (int i = -500; i <= 500; ++i) clean &= draggedValue(1, i, 0.1) == (10 + i) / 10.0 && draggedValue(1, i, 0.002) == (1000 + 2 * i) / 1000.0;
    check(clean, "a value dragged any distance is the plain decimal");
    check(onDecimals(0.2 + 0.1, 1e-7) == 0.3 && onDecimals(0.05 + 0.01, 1e-8) == 0.06 && onDecimals(4.900000000000004 + 1, 1e-6) == 5.9, "a stepped value lands on clean decimals");
    std::puts("[V] Variables and expressions");
    auto value = [](const Part& p, const std::string& e, double& v) { return evaluateInPart(p, e, v); };
    Part p = stack();
    p.variables = {{"width", "2"}, {"half", "width/2"}, {"tall", "half*3 + 1"}};
    double v = 0;
    struct Case { const char* text; double expect; };
    for (const Case& c : {Case{"1+2*3", 7}, {"(1+2)*3", 9}, {"2^3^2", 512}, {"-2^2", -4}, {"10/4", 2.5}, {"sin(90)", 1}, {"cos(0)", 1}, {"sqrt(16)", 4}, {"abs(-3)", 3},
                          {"min(4,2,8)", 2}, {"max(4,2,8)", 8}, {"pow(2,5)", 32}, {"round(2.6)", 3}, {"pi*0", 0}, {"width", 2}, {"half", 1}, {"tall", 4}, {" width * ( half + 1 ) ", 4}, {"1.5e1", 15}, {"cylinder1.depth", 1.5}, {"cube1.depth", 2}}) {
        bool ok = value(p, c.text, v);
        check(ok && std::abs(v - c.expect) < 1e-9, std::string("expression ") + c.text + " = " + std::to_string(c.expect) + ", got " + std::to_string(v));
    }
    for (const char* bad : {"", "1+", "(1", "1/0", "nope", "sin()", "sqrt(-1)", "1 2", "foo(1)", "cube1.nope", "nope.radius", "$"})
        check(!value(p, bad, v), std::string("bad expression is rejected: ") + bad);
    // Units after a number, in any case, into the part's own unit; degrees stay, radians turn into degrees.
    {
        Part mm = p;
        mm.scale = 0.001;
        for (const Case& c : {Case{"3cm", 30}, {"3CM", 30}, {"3 Cm", 30}, {"3m", 3000}, {"3M", 3000}, {"2mm", 2}, {"1in", 25.4}, {"1IN + 5MM", 30.4},
                              {"90deg", 90}, {"90DEG", 90}, {"90 Degrees", 90},{"1RAD", 180 / 3.14159265358979323846}, {"width*2cm", 2 * 2 * 10}}) {
            const bool ok = value(mm, c.text, v);
            check(ok && std::abs(v - c.expect) < 1e-9, std::string("unit ") + c.text + " = " + std::to_string(c.expect) + ", got " + std::to_string(v));
        }
        check(numberWithUnit(mm, "3CM", v) && std::abs(v - 30) < 1e-9, "a number with a unit stays a plain number");
        check(!numberWithUnit(mm, "3cm+1", v) && !numberWithUnit(mm, "width", v), "only a lone number with a unit is a plain number");
        check(!value(mm, "3furlongs", v), "an unknown unit is rejected");
    }

    // A variable reaches every kind of field, and the mesh follows with no other change: the block's height, the
    // cylinder's sides, and the cylinder's sketch, raised by a reference to the block's height so it stays on top.
    StackOptions noCone; noCone.cone = false;
    Part q = stack(noCone);
    q.variables = {{"h", "2"}, {"n", "12"}};
    auto* w = feat(q, "cylinder1");
    feat(q, "cube1")->exprs["depth"] = "h"; w->exprs["sides"] = "n";
    sketchOf(q, "cylinder1")->offsetExpr = "cube1.depth - 2";
    const std::string wall = face(q, "cylinder1", "wall");
    Out o = make(q); healthy(o, "variable-driven part");
    check(rootTris(o, wall) == 24, "a variable sets the side count, got " + std::to_string(rootTris(o, wall)));
    q.variables[0].expr = "3"; q.variables[1].expr = "8";
    Out o2 = make(q); healthy(o2, "after changing the variables");
    check(rootTris(o2, wall) == 16, "changing the variable changes the mesh, got " + std::to_string(rootTris(o2, wall)));
    double top = -1e9;
    for (const Vert& vv : o2.m.verts) top = std::max(top, vv.p[2]);
    check(std::abs(top - 4.5) < 1e-9, "the cylinder follows through a field reference, top at " + std::to_string(top));
    q.variables[0].expr = "0"; // a block of no height
    check(!rebuild(q).ok, "an impossible value is rejected, so the last good part stays");

    // Loops are named clearly instead of hanging or crashing.
    Part loop = stack();
    loop.variables = {{"a", "b+1"}, {"b", "a+1"}};
    Build bl = rebuild(loop);
    check(!bl.ok && bl.error.find("circular") != std::string::npos, "a circular variable is reported: " + bl.error);
    Part loop2 = stack();
    feat(loop2, "cylinder1")->exprs["depth"] = "cube1.depth"; feat(loop2, "cube1")->exprs["depth"] = "cylinder1.depth";
    Build bl2 = rebuild(loop2);
    check(!bl2.ok && bl2.error.find("circular") != std::string::npos, "a circular field reference is reported: " + bl2.error);
    Part dup = stack(); dup.variables = {{"a", "1"}, {"a", "2"}};
    check(!rebuild(dup).ok, "duplicate variable names are rejected");
    Part badName = stack(); badName.variables = {{"sin", "1"}};
    check(!rebuild(badName).ok, "a variable can't take a function's name");

    // Renaming carries through every use, and doesn't touch names that merely contain it.
    Part r = stack();
    r.variables = {{"w", "2"}, {"w2", "w*2"}};
    feat(r, "cube1")->exprs["depth"] = "w + w2";
    std::string err;
    check(renameVariable(r, "w", "width", &err), "rename: " + err);
    check(r.variables[1].expr == "width*2" && feat(r, "cube1")->exprs["depth"] == "width + w2", "rename updates every use, got " + feat(r, "cube1")->exprs["depth"]);
    check(!renameVariable(r, "width", "w2", &err), "can't rename onto an existing name");
    check(!renameVariable(r, "width", "2bad", &err), "can't rename to an invalid name");
    check(countVariableUses(r, "width") == 2, "uses are counted");

    // Project files keep all of it, and older files still open.
    std::string text = serializeProject(q);
    Part back;
    check(parseProject(text, back, &err) && serializeProject(back) == text, "variables survive a project round trip: " + err);
    // A part made of primitives, which Argon no longer has, is refused and says why.
    Part old;
    check(!parseProject("CMPROJECT\t1\nscale\t2\nfeature\ta\tbox\tbase\t0\t0\t0\t1\t1\t1\t0\t24\t0\t0\t0.1\n", old, &err) && err.find("primitives") != std::string::npos, "a part with a box is refused with why: " + err);
}

static Sketch rectSketch(double w, double h, const std::string& id = "sketch1") {
    Sketch s; s.id = id;
    s.points = {{1, 0, 0}, {2, w, 0}, {3, w, h}, {4, 0, h}};
    auto line = [](int e, int a, int b) { SkEntity l; l.id = e; l.p0 = a; l.p1 = b; return l; };
    s.entities = {line(11, 1, 2), line(12, 2, 3), line(13, 3, 4), line(14, 4, 1)};
    s.nextId = 100;
    auto con = [](int cid, ConType t, int a, int b = 0, double v = 0, double v2 = 0) { SkConstraint c; c.id = cid; c.type = t; c.a = a; c.b = b; c.value = v; c.value2 = v2; return c; };
    s.constraints = {con(21, ConType::Horizontal, 11), con(22, ConType::Vertical, 12), con(23, ConType::Horizontal, 13), con(24, ConType::Vertical, 14), con(25, ConType::Fix, 1, 0, 0, 0),
                     con(26, ConType::HDistance, 1, 2, w), con(27, ConType::VDistance, 2, 3, h)};
    return s;
}

static void sketchTests() {
    std::puts("[K] Sketches and solver");
    { // Copy and paste: a dimensioned rectangle into another sketch, without what ties it to the rest of its own
        Sketch from = rectSketch(2, 1);
        from.entities[2].construction = true;
        from.constraints[5].expr = "1 + 1";
        from.points.push_back({50, 0, 0});
        from.constraints.push_back([] { SkConstraint c; c.id = 60; c.type = ConType::Coincident; c.a = 1; c.b = 50; return c; }()); // to a point left behind
        const int ref = skAddPoint(from, 2, 1);
        from.refs.push_back({kOriginKey, ref, 0});
        skAddConstraint(from, ConType::Coincident, 3, ref); // to a reference
        Sketch clip = skCopy(from, {11, 12, 13, 14, ref});
        check(clip.points.size() == 4 && clip.entities.size() == 4 && clip.constraints.size() == 7 && clip.refs.empty(),
              "copy takes the curves, their points and the constraints among them only, got " + std::to_string(clip.points.size()) + " points, " +
              std::to_string(clip.constraints.size()) + " constraints");
        Sketch to; to.id = "to";
        skAddPoint(to, 9, 9);
        const std::vector<int> pasted = skPaste(to, clip, 5, 3);
        std::set<int> ids;
        for (const SkPoint& p : to.points) ids.insert(p.id);
        for (const SkEntity& e : to.entities) ids.insert(e.id);
        for (const SkConstraint& c : to.constraints) ids.insert(c.id);
        check(ids.size() == to.points.size() + to.entities.size() + to.constraints.size() && pasted.size() == 4 && to.nextId > *ids.rbegin(),
              "pasted items get new ids, and the curves are returned to select");
        check(findEntity(to, pasted[2]) && findEntity(to, pasted[2])->construction, "construction stays");
        bool expr = false;
        for (const SkConstraint& c : to.constraints) if (c.type == ConType::HDistance && c.expr == "1 + 1") expr = true;
        check(expr, "a dimension keeps its expression");
        SolveResult r = solveSketch(to);
        const SkPoint* corner = findPoint(to, findEntity(to, pasted[1])->p1);
        check(r.ok && r.dof == 2 && corner && std::abs(corner->x - 7) < 1e-7 && std::abs(corner->y - 4) < 1e-7,
              "the pasted rectangle solves fully defined where it was put, dof " + std::to_string(r.dof));
        skPaste(to, clip, -5, 0);
        r = solveSketch(to);
        check(r.ok && r.dof == 2 && to.entities.size() == 8, "pasting again into the same sketch makes a second, separate copy");
    }
    spaceTests();
    {
        Sketch s = rectSketch(2, 1);
        SolveResult r = solveSketch(s);
        check(r.ok && r.dof == 0, "a dimensioned rectangle is fully defined, dof " + std::to_string(r.dof));
        s.constraints[5].value = 3;
        r = solveSketch(s);
        check(r.ok && std::abs(findPoint(s, 3)->x - 3) < 1e-7 && std::abs(findPoint(s, 3)->y - 1) < 1e-7, "changing a dimension moves the sketch");
        Sketch open = rectSketch(2, 1);
        open.constraints.resize(4);
        r = solveSketch(open);
        check(r.ok && r.dof == 4, "without dimensions a rectangle has 4 ways to move, got " + std::to_string(r.dof));
        double before = findPoint(open, 1)->x;
        SkDrag d{3, 5, 4};
        r = solveSketch(open, &d);
        check(r.ok && std::abs(findPoint(open, 3)->x - 5) < 1e-6 && std::abs(findPoint(open, 3)->y - 4) < 1e-6 && std::abs(findPoint(open, 1)->x - before) < 1e-6, "dragging moves a corner and the rest follows only as needed");
        check(std::abs(findPoint(open, 2)->y - findPoint(open, 1)->y) < 1e-7, "a drag can't break a constraint");
        Sketch conflict = rectSketch(2, 1);
        SkConstraint c; c.id = 90; c.type = ConType::HDistance; c.a = 1; c.b = 2; c.value = 5;
        conflict.constraints.push_back(c);
        double x = findPoint(conflict, 2)->x;
        r = solveSketch(conflict);
        check(!r.ok && !r.conflicting.empty() && findPoint(conflict, 2)->x == x, "contradicting dimensions are reported and change nothing");
    }
    {
        // Each constraint type does what it says.
        auto base = [] { Sketch s; s.id = "t"; s.points = {{1, 0, 0}, {2, 2, 0.5}, {3, 1, 3}, {4, 3, 3.5}, {5, 5, 5}, {6, 0.7, 0.2}};
            SkEntity a; a.id = 11; a.p0 = 1; a.p1 = 2; SkEntity b; b.id = 12; b.p0 = 3; b.p1 = 4; SkEntity k; k.id = 13; k.type = SkType::Circle; k.p0 = 5; k.r = 1; SkEntity m; m.id = 14; m.type = SkType::Circle; m.p0 = 6; m.r = 0.4; s.entities = {a, b, k, m}; return s; };
        auto with = [&](ConType t, int a, int b, double v = 0) { Sketch s = base(); SkConstraint c; c.id = 50; c.type = t; c.a = a; c.b = b; c.value = v; s.constraints.push_back(c); SolveResult r = solveSketch(s); check(r.ok, "constraint type " + std::to_string((int)t) + " solves"); return s; };
        auto dirOf = [](const Sketch& s, int e, double& dx, double& dy) { const SkEntity* l = findEntity(s, e); dx = findPoint(s, l->p1)->x - findPoint(s, l->p0)->x; dy = findPoint(s, l->p1)->y - findPoint(s, l->p0)->y; };
        double ax, ay, bx, by;
        Sketch s = with(ConType::Parallel, 11, 12); dirOf(s, 11, ax, ay); dirOf(s, 12, bx, by);
        check(std::abs(ax * by - ay * bx) < 1e-6, "parallel");
        s = with(ConType::Perpendicular, 11, 12); dirOf(s, 11, ax, ay); dirOf(s, 12, bx, by);
        check(std::abs(ax * bx + ay * by) < 1e-6, "perpendicular");
        s = with(ConType::Equal, 11, 12); dirOf(s, 11, ax, ay); dirOf(s, 12, bx, by);
        check(std::abs(std::hypot(ax, ay) - std::hypot(bx, by)) < 1e-6, "equal length");
        s = with(ConType::Equal, 13, 14);
        check(std::abs(findEntity(s, 13)->r - findEntity(s, 14)->r) < 1e-6, "equal radius");
        s = with(ConType::Coincident, 1, 3);
        check(std::abs(findPoint(s, 1)->x - findPoint(s, 3)->x) < 1e-6, "coincident");
        { // Intersection: point 6 where line 11 and circle 13 cross, though neither ends there
            Sketch x = base();
            SkConstraint c; c.id = 50; c.type = ConType::Intersection; c.a = 6; c.b = 11; c.axis = 13;
            x.constraints.push_back(c);
            const bool ok = solveSketch(x).ok;
            const SkPoint* p = findPoint(x, 6); const SkPoint* q0 = findPoint(x, 1); const SkPoint* q1 = findPoint(x, 2); const SkPoint* center = findPoint(x, 5);
            const double dx = q1->x - q0->x, dy = q1->y - q0->y, offLine = std::abs((p->x - q0->x) * dy - (p->y - q0->y) * dx) / std::hypot(dx, dy);
            const double offCircle = std::abs(std::hypot(p->x - center->x, p->y - center->y) - findEntity(x, 13)->r);
            check(ok && offLine < 1e-6 && offCircle < 1e-6, "intersection: the point is on both curves, off by " + std::to_string(offLine) + " and " + std::to_string(offCircle));
            Part part; part.sketches = {x};
            Part back; std::string err;
            check(parseProject(serializeProject(part), back, &err) && back.sketches[0].constraints.back().type == ConType::Intersection && back.sketches[0].constraints.back().axis == 13, "intersection survives saving: " + err);
        }
        { // Merging: a line's end dropped on another line's end becomes that point, with no relation left between them
            Sketch m = base();
            SkConstraint c; c.id = 51; c.type = ConType::Coincident; c.a = 2; c.b = 3; m.constraints.push_back(c);
            const bool merged = skMergePoints(m, 3, 2);
            check(merged && !findPoint(m, 2) && findEntity(m, 11)->p1 == 3 && findEntity(m, 12)->p0 == 3 && m.constraints.empty() && solveSketch(m).ok, "merging two ends makes one shared point and drops the Coincident");
            check(!skMergePoints(m, 1, 3), "a line's two ends can't merge");
        }
        { // Path Length: line 11 and circle 13 together 12 long, driving; then driven, reading it back
            Sketch pl = base();
            SkConstraint c; c.id = 50; c.type = ConType::PathLength; c.a = 11; c.path = {11, 13}; c.value = 12;
            pl.constraints = {c};
            const bool ok = solveSketch(pl).ok;
            auto total = [](const Sketch& k) {
                const SkEntity* l = findEntity(k, 11);
                return std::hypot(findPoint(k, l->p1)->x - findPoint(k, l->p0)->x, findPoint(k, l->p1)->y - findPoint(k, l->p0)->y) + 2 * 3.14159265358979323846 * findEntity(k, 13)->r;
            };
            check(ok && std::abs(total(pl) - 12) < 1e-6, "path length drives a line and a circle to 12 in all, got " + std::to_string(total(pl)));
            pl.constraints[0].driven = true;
            pl.constraints[0].value = 0;
            solveSketch(pl);
            check(std::abs(pl.constraints[0].value - total(pl)) < 1e-6, "a driven path length reads the curves' length");
            Part part; part.sketches = {pl};
            Part back; std::string err;
            check(parseProject(serializeProject(part), back, &err) && back.sketches[0].constraints[0].path == std::vector<int>{11, 13} && back.sketches[0].constraints[0].type == ConType::PathLength,
                  "path length survives saving: " + err);
        }
        { // Driven: a second size on the same line holds nothing and reads what the driving one sets
            Sketch d = base();
            SkConstraint driving; driving.id = 50; driving.type = ConType::Distance; driving.a = 1; driving.b = 2; driving.value = 4;
            SkConstraint driven = driving; driven.id = 51; driven.value = 99; driven.driven = true;
            SkConstraint angle; angle.id = 52; angle.type = ConType::Angle; angle.a = 11; angle.b = 12; angle.value = 1; angle.driven = true;
            d.constraints = {driving, driven, angle};
            const SolveResult r = solveSketch(d);
            const SkPoint* p = findPoint(d, 1); const SkPoint* q = findPoint(d, 2);
            const SkConstraint* got = nullptr; const SkConstraint* gotAngle = nullptr;
            for (const SkConstraint& c : d.constraints) { if (c.id == 51) got = &c; if (c.id == 52) gotAngle = &c; }
            check(r.ok && r.redundant.empty() && std::abs(std::hypot(p->x - q->x, p->y - q->y) - 4) < 1e-6 && got && std::abs(got->value - 4) < 1e-6,
                  "a driven dimension reads the size and doesn't over-define, got " + std::to_string(got ? got->value : -1));
            const double ax = q->x - p->x, ay = q->y - p->y, bx = findPoint(d, 4)->x - findPoint(d, 3)->x, by = findPoint(d, 4)->y - findPoint(d, 3)->y;
            const double real = std::abs(std::atan2(ax * by - ay * bx, ax * bx + ay * by) * 180 / 3.14159265358979323846);
            check(gotAngle && std::abs(gotAngle->value - real) < 1e-6, "a driven angle reads the lines' angle: " + std::to_string(real) + ", got " + std::to_string(gotAngle ? gotAngle->value : -1));
            Part part; part.sketches = {d};
            Part back; std::string err;
            { // how a dimension shows
            SkConstraint& k = part.sketches[0].constraints[1];
            k.showText = kDimTextAlong; k.showArrows = kDimArrowsInside; k.showCentered = 0; k.showOffset = 1; k.slid = true; k.offU = 0.5; k.offV = -0.25;
            k.tolType = 2; k.tolPlus = 0.25; k.tolMinus = 0.05; k.decimals = 3; k.tolDecimals = 7; k.removeInner = 1;
            Part shown;
            const bool read = parseProject(serializeProject(part), shown, &err);
            const SkConstraint r = read ? shown.sketches[0].constraints[1] : SkConstraint();
            check(read && r.showText == kDimTextAlong && r.showArrows == kDimArrowsInside && r.showCentered == 0 && r.showOffset == 1 && r.slid && r.offU == 0.5 && r.offV == -0.25 &&
                  shown.sketches[0].constraints[0].showText == -1, "a dimension's display survives saving: " + err);
            check(read && r.tolType == 2 && r.tolPlus == 0.25 && r.tolMinus == 0.05 && r.decimals == 3 && r.tolDecimals == 7 && r.removeInner == 1 &&
                  shown.sketches[0].constraints[0].tolType == -1 && shown.sketches[0].constraints[0].decimals == -1, "a dimension's tolerance and precision survive saving: " + err);
        }
        check(parseProject(serializeProject(part), back, &err) && back.sketches[0].constraints[1].driven && !back.sketches[0].constraints[0].driven, "driven survives saving: " + err);
        }
        s = with(ConType::Radius, 13, 0, 2.5);
        check(std::abs(findEntity(s, 13)->r - 2.5) < 1e-6, "radius");
        s = with(ConType::Distance, 1, 2, 4);
        check(std::abs(std::hypot(findPoint(s, 1)->x - findPoint(s, 2)->x, findPoint(s, 1)->y - findPoint(s, 2)->y) - 4) < 1e-6, "distance");
        s = with(ConType::Concentric, 13, 14);
        check(std::abs(findPoint(s, 5)->x - findPoint(s, 6)->x) < 1e-6, "concentric");
        s = with(ConType::Midpoint, 3, 11);
        check(std::abs(findPoint(s, 3)->x - 0.5 * (findPoint(s, 1)->x + findPoint(s, 2)->x)) < 1e-6, "midpoint");
        { // a point at an arc's middle, on a short arc and on one past half a turn
            for (double turn : {1.2, 4.5}) {
                Sketch k;
                const double from = 2.5; // so the turn crosses the angle where atan2 jumps
                k.points = {{1, 0, 0}, {2, 3 * std::cos(from), 3 * std::sin(from)}, {3, 3 * std::cos(from + turn), 3 * std::sin(from + turn)}, {4, 5, 1}};
                SkEntity arc; arc.id = 5; arc.type = SkType::Arc; arc.p0 = 1; arc.p1 = 2; arc.p2 = 3; arc.r = 3;
                k.entities = {arc};
                k.nextId = 10;
                double x = 0, y = 0;
                check(skMidpoint(k, arc, x, y) && std::hypot(x - 3 * std::cos(from + turn / 2), y - 3 * std::sin(from + turn / 2)) < 1e-9, "an arc's middle is half way round it");
                k.points[3].x = x + 0.4; k.points[3].y = y - 0.3;
                skAddConstraint(k, ConType::Midpoint, 4, 5);
                const SolveResult r = solveSketch(k);
                const SkEntity* e = findEntity(k, 5);
                check(r.ok && e && skMidpoint(k, *e, x, y) && std::hypot(findPoint(k, 4)->x - x, findPoint(k, 4)->y - y) < 1e-6, "Midpoint on an arc");
            }
        }
        s = with(ConType::PointOnEntity, 1, 13);
        check(std::abs(std::hypot(findPoint(s, 1)->x - findPoint(s, 5)->x, findPoint(s, 1)->y - findPoint(s, 5)->y) - findEntity(s, 13)->r) < 1e-6, "point on circle");
        s = with(ConType::Tangent, 11, 13); {
            const SkEntity* l = findEntity(s, 11); double x0 = findPoint(s, l->p0)->x, y0 = findPoint(s, l->p0)->y; dirOf(s, 11, ax, ay);
            double d = std::abs((findPoint(s, 5)->x - x0) * ay - (findPoint(s, 5)->y - y0) * ax) / std::hypot(ax, ay);
            check(std::abs(d - findEntity(s, 13)->r) < 1e-6, "tangent"); }
        s = with(ConType::Angle, 11, 12, 30); dirOf(s, 11, ax, ay); dirOf(s, 12, bx, by);
        check(std::abs(std::atan2(ax * by - ay * bx, ax * bx + ay * by) * 180 / 3.14159265358979 - 30) < 1e-5, "angle");
    }
    {
        // Sketch to solid, with names built from permanent curve ids.
        Part p;
        p.sketches = {rectSketch(2, 1)};
        Feature e; e.id = "extrude1"; e.kind = Kind::Extrude; e.op = Op::Base; e.sketch = "sketch1"; e.c = 3;
        p.features = {e};
        Out o = make(p); healthy(o, "extruded rectangle");
        check(std::abs(o.c.volume - 6) < 1e-6, "2 x 1 x 3 has volume 6, got " + std::to_string(o.c.volume));
        for (const char* n : {"extrude1/start", "extrude1/end", "extrude1/side/e11", "extrude1/side/e12", "extrude1/side/e13", "extrude1/side/e14"})
            check(hasRoot(o, n), std::string("named face ") + n);
        check(o.m.polys.size() == 6, "a box from a sketch is 6 quads");

        // Variables drive sketch dimensions, and names survive the change.
        p.variables = {{"width", "4"}, {"deep", "width/2"}};
        p.sketches[0].constraints[5].expr = "width";
        p.features[0].exprs["depth"] = "deep";
        Out o2 = make(p); healthy(o2, "variable-driven sketch");
        check(std::abs(o2.c.volume - 8) < 1e-6, "4 x 1 x 2 has volume 8, got " + std::to_string(o2.c.volume));
        check(hasRoot(o2, "extrude1/side/e12"), "curve names survive a dimension change");

        // A later blend keeps working across a sketch edit, because it references those names.
        p.features.push_back(blend("fillet1", Kind::Fillet, 0.2, {{"extrude1/end", "extrude1/side/e12"}}));
        Out o3 = make(p); healthy(o3, "fillet on an extruded edge");
        p.variables[0].expr = "5";
        Out o4 = make(p); healthy(o4, "sketch edit under a fillet");
        check(hasRoot(o4, "fillet1/" + edgeKey("extrude1/end", "extrude1/side/e12")), "the fillet follows the sketch edit");

        // Boolean operations on a sketch solid.
        Part cut = stack();
        cut.features.pop_back();
        Sketch hole; hole.id = "sketch1"; hole.points = {{1, 0, 0}}; SkEntity k; k.id = 11; k.type = SkType::Circle; k.p0 = 1; k.r = 0.3; hole.entities = {k};
        cut.sketches.push_back(hole);
        Feature ce; ce.id = "extrude1"; ce.kind = Kind::Extrude; ce.op = Op::Cut; ce.sketch = "sketch1"; ce.c = 5;
        cut.features.push_back(ce);
        Out oc = make(cut); healthy(oc, "cut from a sketch circle");
        check(hasRoot(oc, "extrude1/side/e11"), "the hole wall is named after its circle");
        int q, t;
        polyCount(oc, "extrude1/side/e11", q, t);
        std::printf("  sketch hole wall: %d quads, %d tris\n", q, t);
    }
    {
        // A circle inside a rectangle is a hole, and open profiles explain themselves.
        Part p;
        Sketch s = rectSketch(4, 4);
        s.points.push_back({5, 2, 2});
        SkEntity k; k.id = 15; k.type = SkType::Circle; k.p0 = 5; k.r = 1; s.entities.push_back(k);
        p.sketches = {s};
        Feature e; e.id = "extrude1"; e.kind = Kind::Extrude; e.op = Op::Base; e.sketch = "sketch1"; e.c = 1;
        p.features = {e};
        Out o = make(p); healthy(o, "profile with a hole");
        double expect = 16 - 3.14159265358979;
        check(std::abs(o.c.volume - expect) < 0.08, "volume is close to 16 - pi, got " + std::to_string(o.c.volume));
        Part openP = p;
        openP.sketches[0].entities.erase(openP.sketches[0].entities.begin());
        Build bo = rebuild(openP);
        check(!bo.ok && bo.error.find("isn't closed") != std::string::npos, "an open profile says where: " + bo.error);
        Part noSketch = p; noSketch.features[0].sketch = "missing";
        check(!rebuild(noSketch).ok, "a missing sketch is reported");
        Part flat = p; flat.features[0].c = 0;
        check(!rebuild(flat).ok, "zero depth is reported");
    }
    {
        // Revolve: a rectangle around an axis gives a ring, and a right triangle gives a cone.
        Part p;
        Sketch s = rectSketch(1, 2);
        for (SkPoint& q : s.points) q.x += 1;
        s.constraints[4].value = 1;
        s.points.push_back({5, 0, 0}); s.points.push_back({6, 0, 1});
        SkEntity ax; ax.id = 15; ax.p0 = 5; ax.p1 = 6; ax.construction = true; s.entities.push_back(ax);
        p.sketches = {s};
        Feature r; r.id = "revolve1"; r.kind = Kind::Revolve; r.op = Op::Base; r.sketch = "sketch1"; r.axis = 15; r.a = 360; r.sides = 48;
        p.features = {r};
        Out o = make(p); healthy(o, "revolved ring");
        double expect = 3.14159265358979 * (4 - 1) * 2;
        check(std::abs(o.c.volume - expect) < 0.2, "ring volume is close to 6 pi, got " + std::to_string(o.c.volume));
        for (const char* n : {"revolve1/side/e11", "revolve1/side/e12", "revolve1/side/e13", "revolve1/side/e14"})
            check(hasRoot(o, n), std::string("every revolved face is named after its curve: ") + n);
        for (const auto& f : o.m.faces) check(f.root.find("/face") == std::string::npos, "no fallback names on a revolve: " + f.id);
        p.features[0].a = 90;
        Out q = make(p); healthy(q, "quarter revolve");
        check(hasRoot(q, "revolve1/start") && hasRoot(q, "revolve1/end"), "a partial revolve has end faces");
        check(std::abs(q.c.volume - expect / 4) < 0.1, "a quarter revolve has a quarter of the volume, got " + std::to_string(q.c.volume));
    }
    {
        // Revolve around a side of its own closed profile: picking that side used to open the loop and reject the edit.
        Part p;
        Sketch s = rectSketch(1, 2);
        p.sketches = {s};
        Feature r; r.id = "revolve1"; r.kind = Kind::Revolve; r.op = Op::Base; r.sketch = "sketch1"; r.a = 360; r.sides = 48;
        for (const SkEntity& e : s.entities) { r.axis = e.id; break; }
        p.features = {r};
        Build own = rebuild(p);
        check(own.ok, "a revolve can use a side of its own profile as its axis: " + own.error);
        // And an open profile whose ends sit on the axis is closed by it.
        Part open;
        Sketch half;
        half.id = "sketch1";
        int a = skAddPoint(half, 0, 0), b = skAddPoint(half, 1, 0), c = skAddPoint(half, 1, 2), d = skAddPoint(half, 0, 2);
        skAddLine(half, a, b); skAddLine(half, b, c); skAddLine(half, c, d);
        int axisA = skAddPoint(half, 0, -1), axisB = skAddPoint(half, 0, 3);
        Feature o2 = r;
        o2.axis = skAddLine(half, axisA, axisB);
        open.sketches = {half};
        open.features = {o2};
        Build closed = rebuild(open);
        check(closed.ok, "an open profile with both ends on the axis is closed by it: " + closed.error);
    }
    {
        Part p = stack();
        p.sketches.push_back(rectSketch(2, 1));
        p.sketches.back().constraints[5].expr = "w";
        p.variables = {{"w", "2"}};
        std::string err, text = serializeProject(p);
        Part back;
        check(parseProject(text, back, &err) && serializeProject(back) == text, "sketches survive a project round trip: " + err);
        Out a = make(p), b = make(back);
        check(a.b.ok && b.b.ok && meshHash(a.m) == meshHash(b.m), "a loaded sketch part rebuilds identically");
        check(!parseProject("CMPROJECT\t2\nsketch\ts\t0\t0\t1\t\nskentity\t1\t0\t8\t9\t0\t1\t0\n", back), "a curve with missing points is rejected");
    }
}

static void faceAndTrimTests() {
    std::puts("[F] Sketch on a face, and trim");
    {
        Part p;
        prim(p, "cube1", Shape::Block, Op::Base, 0, 0, 0, 2, 2, 2).exprs["depth"] = "tall";
        p.variables = {{"tall", "2"}};
        const std::string topName = face(p, "cube1", "top");
        Build base = rebuild(p);
        const TopoDS_Face* top = nullptr;
        for (const auto& f : base.faces) if (f.root == topName) top = &f.face;
        Sketch s; s.id = "sketch1";
        check(top && sketchAttachToFace(s, *top, topName, 1, false), "a sketch attaches to a flat face");
        check(std::abs(s.origin[2] - 2) < 1e-9, "the sketch sits on the top face, z " + std::to_string(s.origin[2]));
        double x = s.xdir[1] * s.ydir[2] - s.xdir[2] * s.ydir[1], y = s.xdir[2] * s.ydir[0] - s.xdir[0] * s.ydir[2], z = s.xdir[0] * s.ydir[1] - s.xdir[1] * s.ydir[0];
        check(std::abs(x) < 1e-9 && std::abs(y) < 1e-9 && z > 0.99, "the sketch looks from outside the part");
        int c = skAddPoint(s, 0, 0); skAddCircle(s, c, 0.5);
        p.sketches.push_back(s);
        Feature e; e.id = "extrude1"; e.kind = Kind::Extrude; e.op = Op::Union; e.sketch = "sketch1"; e.c = 1;
        p.features.push_back(e);
        Out o = make(p); healthy(o, "boss on a face");
        const double pi = 3.14159265358979;
        check(std::abs(o.c.volume - (8 + pi * 0.25)) < 0.05, "volume is the box plus the boss, got " + std::to_string(o.c.volume));
        double top1 = -1e9;
        for (const Vert& v : o.m.verts) top1 = std::max(top1, v.p[2]);
        check(std::abs(top1 - 3) < 1e-9, "the boss rises from the face, top " + std::to_string(top1));
        p.variables[0].expr = "4";
        Out moved = make(p); healthy(moved, "taller box under a face sketch");
        double top2 = -1e9;
        for (const Vert& v : moved.m.verts) top2 = std::max(top2, v.p[2]);
        check(std::abs(top2 - 5) < 1e-9, "the sketch follows its face when the part changes, top " + std::to_string(top2));

        p.variables[0].expr = "2";
        p.features[1].op = Op::Cut; p.features[1].c = -1;
        Out hole = make(p); healthy(hole, "pocket cut from a face sketch");
        check(std::abs(hole.c.volume - (8 - pi * 0.25)) < 0.05, "a pocket removes material, volume " + std::to_string(hole.c.volume));

        std::string err, text = serializeProject(p);
        Part back;
        check(parseProject(text, back, &err) && serializeProject(back) == text, "a face sketch survives a project round trip: " + err);

        Part lost = p;
        lost.sketches.back().face = "cube1/nothing";
        Out gone = make(lost);
        check(gone.b.ok && anyIssue(gone, "no longer exists"), "a lost face is flagged and the sketch stays put");
        Part round; prim(round, "c", Shape::Cylinder, Op::Base, 0, 0, 0, 1, 1);
        const std::string roundWall = face(round, "c", "wall");
        Build rb = rebuild(round);
        Sketch curved;
        bool attached = false;
        for (const auto& f : rb.faces) if (f.root == roundWall) attached = sketchAttachToFace(curved, f.face, f.root, 1, false);
        check(!attached, "a curved face is refused");
    }
    {
        // Two overlapping rectangles, joined into one outline by trimming the four inner pieces.
        Sketch s; s.id = "sketch1";
        std::vector<int> a = skAddRectangle(s, 0, 0, 2, 2), b = skAddRectangle(s, 1, 1, 3, 3);
        check(skTrim(s, a[1], 2, 1.5), "trim the first rectangle's right side");
        check(skTrim(s, a[2], 1.5, 2), "trim its top");
        check(skTrim(s, b[0], 1.5, 1), "trim the second rectangle's bottom");
        check(skTrim(s, b[3], 1, 1.5), "trim its left side");
        SolveResult r = solveSketch(s);
        check(r.ok, "the trimmed sketch still solves");
        Part p; p.sketches = {s};
        Feature e; e.id = "extrude1"; e.kind = Kind::Extrude; e.op = Op::Base; e.sketch = "sketch1"; e.c = 1;
        p.features = {e};
        Out o = make(p); healthy(o, "joined rectangles");
        check(std::abs(o.c.volume - 7) < 1e-6, "the joined outline has area 7, got " + std::to_string(o.c.volume));
        check(o.b.ok && o.m.faces.size() == 10, "8 sides and 2 caps, got " + std::to_string(o.m.faces.size()));
    }
    {
        // More ways to draw: each must solve, leave the right freedom, and extrude to the right area.
        const double kPi = 3.14159265358979323846;
        auto extruded = [&](const Sketch& s, const char* name) {
            Part p; p.sketches = {s};
            Feature e; e.id = "extrude1"; e.kind = Kind::Extrude; e.op = Op::Base; e.sketch = s.id; e.c = 1;
            p.features = {e};
            Out o = make(p); healthy(o, name);
            return o.c.volume;
        };
        auto dofIs = [&](Sketch& s, int want, const std::string& name) {
            SolveResult r = solveSketch(s);
            check(r.ok, name + " solves");
            check(r.dof == want, name + " has " + std::to_string(want) + " ways to move, got " + std::to_string(r.dof));
        };
        {
            Sketch s; s.id = "a";
            int a = skAddPoint(s, 1, 0), b = skAddPoint(s, 0, 1);
            int arc = skAddArcThrough(s, a, b, std::cos(kPi / 4), std::sin(kPi / 4));
            const SkEntity* e = findEntity(s, arc);
            check(e && e->p1 == a && e->p2 == b && std::abs(e->r - 1) < 1e-9, "a 3 point arc through the short side runs from the first point");
            Sketch t; t.id = "a";
            a = skAddPoint(t, 1, 0); b = skAddPoint(t, 0, 1);
            e = findEntity(t, skAddArcThrough(t, a, b, -1, 0));
            check(e && e->p1 == b && e->p2 == a, "a 3 point arc the long way round swaps its ends to stay counter-clockwise");
            int c = skAddPoint(t, 3, 3), d = skAddPoint(t, 4, 4);
            check(!skAddArcThrough(t, c, d, 5, 5), "three points in line make no arc");
        }
        {
            Sketch s; s.id = "r";
            int c = skAddPoint(s, 5, 5);
            skAddCenterRectangle(s, c, 7, 6);
            dofIs(s, 4, "a center rectangle");
            check(std::abs(extruded(s, "center rectangle") - 8) < 1e-6, "a center rectangle spans both sides of its center");
        }
        {
            Sketch s; s.id = "p";
            int a = skAddPoint(s, 0, 0), b = skAddPoint(s, 3, 0), c = skAddPoint(s, 4, 2);
            skAddParallelogram(s, a, b, c);
            dofIs(s, 6, "a parallelogram");
            check(std::abs(extruded(s, "parallelogram") - 6) < 1e-6, "a parallelogram has its base times height");
        }
        {
            Sketch s; s.id = "l";
            int a = skAddPoint(s, 0, 0), b = skAddPoint(s, 4, 0);
            skAddSlot(s, a, b, 1);
            dofIs(s, 5, "a straight slot");
            check(std::abs(extruded(s, "straight slot") - (8 + kPi)) < 0.02 * 12, "a straight slot's area");
            SkDrag d{b, 6, 2};
            solveSketch(s, &d);
            check(solveSketch(s).ok && std::abs(findPoint(s, b)->x - 6) < 1e-5, "a slot follows its center line's end");
            // Nothing holds the width or the far end, so the area is checked against where they ended up.
            const double len = std::hypot(findPoint(s, b)->x - findPoint(s, a)->x, findPoint(s, b)->y - findPoint(s, a)->y);
            double radius = 0;
            for (const SkEntity& e : s.entities) if (e.type == SkType::Arc) radius = e.r;
            const double moved = extruded(s, "moved slot"), wanted = 2 * radius * len + kPi * radius * radius;
            check(std::abs(moved - wanted) < 0.02 * wanted, "a moved slot is still a slot: area " + std::to_string(moved) + ", wanted " + std::to_string(wanted));
        }
        {
            Sketch s; s.id = "m";
            int m = skAddPoint(s, 1, 1), e = skAddPoint(s, 3, 1);
            skAddCenterSlot(s, m, e, 0.5);
            dofIs(s, 5, "a slot from its center");
            check(std::abs(extruded(s, "center slot") - (4 * 1 + kPi * 0.25)) < 0.02 * 12, "a slot from its center runs both ways");
        }
        {
            Sketch s; s.id = "c";
            int a = skAddPoint(s, 5, 0), b = skAddPoint(s, 0, 5);
            check(skAddArcSlot(s, a, b, 5 * std::cos(kPi / 4), 5 * std::sin(kPi / 4), 6).empty(), "an arc slot wider than its arc is refused");
            std::vector<int> slot = skAddArcSlot(s, a, b, 5 * std::cos(kPi / 4), 5 * std::sin(kPi / 4), 1);
            check(slot.size() == 5, "an arc slot is made");
            dofIs(s, 6, "an arc slot");
            const double want = 0.25 * kPi * (36 - 16) + kPi; // a quarter of the ring, and the two half circles at its ends
            check(std::abs(extruded(s, "arc slot") - want) < 0.02 * 12, "an arc slot's area");
        }
        {
            // A polygon's side count comes from a variable, and the lines it keeps keep their face names.
            Sketch s; s.id = "sketch1";
            const int c = skAddPoint(s, 0, 0);
            const int id = skAddPolygon(s, c, 2, 0, 6, "n");
            const std::vector<int> first = s.polygons[0].lines;
            check(id && first.size() == 6, "a polygon gets its six sides");
            dofIs(s, 4, "a polygon");
            Part p; p.variables = {{"n", "5"}}; p.sketches = {s};
            Feature e; e.id = "extrude1"; e.kind = Kind::Extrude; e.op = Op::Base; e.sketch = "sketch1"; e.c = 1;
            p.features = {e};
            auto area = [&](int n) { return n * 0.5 * 4 * std::sin(2 * kPi / n); };
            for (int n : {5, 3, 8, 6}) {
                p.variables[0].expr = std::to_string(n);
                Out o = make(p);
                healthy(o, "polygon of " + std::to_string(n));
                check(o.b.ok && (int)o.m.faces.size() == n + 2, std::to_string(n) + " sides make " + std::to_string(n + 2) + " faces, got " + std::to_string(o.m.faces.size()));
                check(std::abs(o.c.volume - area(n)) < 1e-6, std::to_string(n) + " sides have the right area");
                check(hasRoot(o, "extrude1/side/e" + std::to_string(first[0])) && hasRoot(o, "extrude1/side/e" + std::to_string(first[2])), "a kept side keeps its face name");
            }
            Sketch four = s;
            four.polygons[0].sides = 4;
            check(skApplyGroups(four) && four.polygons[0].lines.size() == 4 && four.polygons[0].points.size() == 4, "a polygon shrinks to four");
            dofIs(four, 4, "a shrunk polygon");
            four.polygons[0].sides = 200;
            skApplyGroups(four);
            check(four.polygons[0].lines.size() == 64, "the side count stops at 64");
            Sketch cut = s;
            skDeleteEntity(cut, first[1]);
            check(cut.polygons.empty(), "deleting a side leaves plain lines");
            {
                // Sketch fillet and chamfer (F, G): the corner stays as a point on both lines, the size is one dimension,
                // the sketch keeps its freedom, and linked corners follow the first.
                Sketch q; q.id = "sketch1";
                skAddRectangle(q, 0, 0, 4, 2);
                auto pointAt = [&](const Sketch& k, double x, double y) { for (const SkPoint& p : k.points) if (std::hypot(p.x - x, p.y - y) < 1e-6) return p.id; return 0; };
                const int pa = pointAt(q, 0, 0), pb = pointAt(q, 4, 0), pc = pointAt(q, 4, 2), pd = pointAt(q, 0, 2);
                skAddConstraint(q, ConType::Fix, pa, 0, 0, 0); // dimensions to the corners, which must hold through the fillets
                skAddConstraint(q, ConType::Distance, pa, pb, 4);
                skAddConstraint(q, ConType::Distance, pa, pd, 2);
                dofIs(q, 0, "a dimensioned rectangle");
                SkCornerBlend fb; std::string whyNot; double r = 0.5;
                const int made = skCornerBlend(q, pa, false, r, 0, fb, &whyNot);
                check(made != 0 && whyNot.empty(), "a sketch fillet is made: " + whyNot);
                dofIs(q, 0, "a filleted rectangle");
                const SkPoint* kept = findPoint(q, pa);
                check(kept && std::abs(kept->x) < 1e-9 && std::abs(kept->y) < 1e-9, "the fillet leaves its corner point where the lines cross");
                // The volume comes from the mesh, which cuts the arc's corners a little, so the arc's own points are checked exactly.
                auto arcIs = [&](double r, const std::string& name) {
                    const SkEntity* arc = findEntity(q, fb.curve);
                    const SkPoint* c = arc ? findPoint(q, arc->p0) : nullptr;
                    const SkPoint* e0 = arc ? findPoint(q, arc->p1) : nullptr;
                    const SkPoint* e1 = arc ? findPoint(q, arc->p2) : nullptr;
                    check(c && std::hypot(c->x - r, c->y - r) < 1e-7 && std::abs(arc->r - r) < 1e-7, name + ": the center is at the radius from both lines");
                    check(e0 && e1 && std::hypot(e0->x, e0->y - r) + std::hypot(e1->x - r, e1->y) < 1e-7, name + ": counter-clockwise, it starts on the left line and ends on the bottom one");
                };
                arcIs(0.5, "sketch fillet");
                double area = extruded(q, "sketch fillet");
                check(std::abs(area - (8 - (0.25 - kPi * 0.25 / 4))) < 0.02 * 0.25, "the fillet takes off the corner's area, got " + std::to_string(area));
                for (SkConstraint& c : q.constraints) if (c.id == fb.size) c.value = 1;
                check(solveSketch(q).ok, "a bigger radius solves");
                arcIs(1, "bigger fillet");
                area = extruded(q, "bigger fillet");
                check(std::abs(area - (8 - (1 - kPi / 4))) < 0.02, "the radius dimension drives the fillet, got " + std::to_string(area));
                const double filleted = area;
                // Chamfer two corners linked: the second's distances follow the first's.
                SkCornerBlend c1, c2; double d = 0.5;
                const int chamfered = skCornerBlend(q, pb, true, d, 0, c1, &whyNot);
                check(chamfered != 0 && whyNot.empty(), "a sketch chamfer is made: " + whyNot);
                const int linkedMade = skCornerBlend(q, pc, true, d, c1.size, c2, &whyNot);
                check(linkedMade != 0, "a linked chamfer is made: " + whyNot);
                dofIs(q, 0, "a filleted and chamfered rectangle");
                area = extruded(q, "sketch chamfers");
                check(std::abs(filleted - area - 2 * 0.125) < 1e-6, "each chamfer takes off its corner exactly, got " + std::to_string(filleted - area));
                int linked = 0;
                for (const SkConstraint& c : q.constraints) if (c.type == ConType::Distance && c.expr == "sketch1.d" + std::to_string(c1.size)) ++linked;
                check(linked == 3, "the chamfers' other distances follow the first one, got " + std::to_string(linked));
                // Line ends joined by a Coincident instead of a shared point.
                Sketch j; j.id = "sketch2";
                const int a0 = skAddPoint(j, 0, 0), a1 = skAddPoint(j, 3, 0), b0 = skAddPoint(j, 0, 0), b1 = skAddPoint(j, 0, 3);
                skAddLine(j, a0, a1); skAddLine(j, b0, b1);
                skAddConstraint(j, ConType::Coincident, a0, b0);
                const int jBefore = solveSketch(j).dof;
                SkCornerBlend jb; double jr = 1;
                check(skCornerBlend(j, a0, false, jr, 0, jb, &whyNot) != 0 && !findPoint(j, b0), "a corner joined by a Coincident is filleted and its other point goes");
                dofIs(j, jBefore, "a filleted Coincident corner");
                // Refused: lines in line; made but warned: too big.
                Sketch straight; straight.id = "sketch3";
                const int s0 = skAddPoint(straight, 0, 0), s1 = skAddPoint(straight, 1, 0), s2 = skAddPoint(straight, 2, 0);
                skAddLine(straight, s0, s1); skAddLine(straight, s1, s2);
                SkCornerBlend sb; double sr = 0.1;
                check(skCornerBlend(straight, s1, false, sr, 0, sb, &whyNot) == 0 && !whyNot.empty(), "lines in line aren't filleted");
                Sketch big; big.id = "sketch4";
                skAddRectangle(big, 0, 0, 1, 1);
                SkCornerBlend bb; double br = 3;
                check(skCornerBlend(big, pointAt(big, 0, 0), false, br, 0, bb, &whyNot) != 0 && !whyNot.empty(), "a fillet too big is made, with a warning");
                SkCornerBlend ab; double auto0 = 0;
                Sketch autoSize; autoSize.id = "sketch5";
                skAddRectangle(autoSize, 0, 0, 4, 2);
                check(skCornerBlend(autoSize, pointAt(autoSize, 0, 0), false, auto0, 0, ab, &whyNot) != 0 && auto0 > 0 && whyNot.empty(), "no size picks one that fits");
                // A line meeting an arc: the fillet touches both, and the arc keeps its circle. The line runs left from the
                // corner, the arc (center 3, 0, radius 3) down from it, so the fillet sits outside the circle.
                auto lineArc = [&](Sketch& k) {
                    k.id = "sketch6";
                    const int c = skAddPoint(k, 0, 0), l = skAddPoint(k, -5, 0), o = skAddPoint(k, 3, 0), e = skAddPoint(k, 3, -3);
                    skAddLine(k, l, c);
                    const int arc = skAddArc(k, o, c, e);
                    return std::pair<int, int>{c, arc};
                };
                {
                    Sketch k;
                    const auto [corner, arc] = lineArc(k);
                    const int before = solveSketch(k).dof;
                    SkCornerBlend kb; double kr = 0.5;
                    check(skCornerBlend(k, corner, false, kr, 0, kb, &whyNot) != 0 && whyNot.empty(), "a line and an arc are filleted: " + whyNot);
                    const SkEntity* f = findEntity(k, kb.curve);
                    const SkPoint* fc = f ? findPoint(k, f->p0) : nullptr;
                    const double cx = 3 - std::sqrt(12.0);
                    check(fc && std::hypot(fc->x - cx, fc->y + 0.5) < 1e-7, "line and arc: the fillet's center is a radius from both");
                    const SkEntity* a = findEntity(k, arc);
                    const SkPoint* start = a ? findPoint(k, a->p1) : nullptr;
                    check(start && start->id != corner && std::abs(std::hypot(start->x - 3, start->y) - 3) < 1e-7 && std::abs(std::hypot(start->x - cx, start->y + 0.5) - 0.5) < 1e-7,
                          "line and arc: the arc now starts where the fillet touches it, on its own circle");
                    check(solveSketch(k).ok, "line and arc: the fillet solves");
                    dofIs(k, before, "a filleted line and arc");
                }
                {
                    Sketch k;
                    const auto [corner, arc] = lineArc(k);
                    SkCornerBlend kb; double kd = 1;
                    check(skCornerBlend(k, corner, true, kd, 0, kb, &whyNot) != 0, "a line and an arc are chamfered: " + whyNot);
                    const SkPoint* start = findPoint(k, findEntity(k, arc)->p1);
                    check(std::abs(std::hypot(start->x, start->y) - 1) < 1e-7 && std::abs(std::hypot(start->x - 3, start->y) - 3) < 1e-7, "line and arc: the chamfer cuts the arc 1 from the corner, on its circle");
                    check(solveSketch(k).ok, "line and arc: the chamfer solves");
                }
                {   // A line meeting a Bezier: the Bezier is cut back and keeps its shape.
                    Sketch k; k.id = "sketch7";
                    const int c = skAddPoint(k, 0, 0), l = skAddPoint(k, -5, 0), ha = skAddPoint(k, 0, -2), hb = skAddPoint(k, 2, -4), e = skAddPoint(k, 4, -4);
                    skAddLine(k, l, c);
                    const int bez = skAddBezierSegment(k, c, ha, hb, e);
                    auto onOld = [&](double x, double y) { // the old curve, sampled finely
                        double best = 1e9;
                        for (int i = 0; i <= 20000; ++i) {
                            const double t = i / 20000.0, u = 1 - t;
                            const double px = 3 * u * t * t * 2 + t * t * t * 4, py = 3 * u * u * t * -2 + 3 * u * t * t * -4 + t * t * t * -4;
                            best = std::min(best, std::hypot(px - x, py - y));
                        }
                        return best < 1e-3;
                    };
                    SkCornerBlend kb; double kr = 0.5;
                    check(skCornerBlend(k, c, false, kr, 0, kb, &whyNot) != 0, "a line and a Bezier are filleted: " + whyNot);
                    const SkEntity* b = findEntity(k, bez);
                    std::vector<std::pair<double, double>> now;
                    if (b) skCurvePolyline(k, *b, now);
                    check(b && b->p0 != c && !now.empty() && onOld(now.front().first, now.front().second) && onOld(now[now.size() / 2].first, now[now.size() / 2].second) && b->p1 == e,
                          "line and Bezier: the Bezier starts on its old path, keeps its shape and its far end");
                    check(solveSketch(k).ok, "line and Bezier: the fillet solves");
                    const SkPoint* fc = findPoint(k, findEntity(k, kb.curve)->p0);
                    check(fc && std::abs(fc->y + 0.5) < 1e-6, "line and Bezier: the fillet's center is a radius from the line");
                }
                {   // NURBS are refused with why.
                    Sketch k; k.id = "sketch8";
                    const int c = skAddPoint(k, 0, 0), l = skAddPoint(k, -5, 0);
                    skAddLine(k, l, c);
                    skAddControlCurve(k, SkType::Nurbs, {c, skAddPoint(k, 1, -2), skAddPoint(k, 2, -3), skAddPoint(k, 4, -4)});
                    SkCornerBlend kb; double kr = 0.5;
                    check(skCornerBlend(k, c, false, kr, 0, kb, &whyNot) == 0 && whyNot.find("NURBS") != std::string::npos, "a NURBS corner is refused with why");
                }
            }
            {
                // An offset: closed goes outward, the side swaps, both ways nests, and it follows its source.
                Sketch q; q.id = "sketch1";
                std::vector<int> rect = skAddRectangle(q, 0, 0, 4, 4);
                std::string whyNot;
                const int off = skAddOffset(q, rect, 1, &whyNot);
                check(off != 0 && q.offsets[0].curves.size() == 4, "a rectangle is offset: " + whyNot);
                dofIs(q, 4, "an offset rectangle");
                check(std::abs(extruded(q, "outward offset") - 20) < 1e-6, "a closed chain goes outward by default");
                const std::vector<int> kept = q.offsets[0].curves;
                q.offsets[0].flip = true;
                check(skApplyGroups(q) && solveSketch(q).ok && q.offsets[0].curves == kept, "reversing keeps the curves' ids");
                check(std::abs(extruded(q, "inward offset") - 12) < 1e-6, "the reversed side is inward");
                q.offsets[0].both = true;
                check(skApplyGroups(q) && solveSketch(q).ok && q.offsets[0].curves2.size() == 4, "both ways makes a second set");
                check(std::abs(extruded(q, "both ways") - 24) < 1e-6, "both ways nests: ring plus island");
                q.offsets[0].both = false;
                check(skApplyGroups(q) && q.offsets[0].curves2.empty() && solveSketch(q).ok, "one way again removes the second set");
                auto dimOf = [](Sketch& k) -> SkConstraint* { for (SkConstraint& c : k.constraints) if (c.id == k.offsets[0].dim) return &c; return nullptr; };
                check(dimOf(q) && dimOf(q)->type == ConType::PointLineDistance && std::abs(dimOf(q)->value - 1) < 1e-9, "an offset's distance is a normal dimension");
                dimOf(q)->value = 3;
                skApplyGroups(q);
                check(!q.offsets[0].problem.empty() && q.offsets[0].curves == kept && solveSketch(q).ok && std::abs(dimOf(q)->value - 1) < 1e-9,
                      "too far inward is refused, changes nothing, and the dimension goes back: " + q.offsets[0].problem);
                dimOf(q)->value = -1; // negative means the other side, and the value stays positive
                skApplyGroups(q);
                check(q.offsets[0].value == 1 && dimOf(q)->value == 1 && !q.offsets[0].flip && q.offsets[0].problem.empty() && solveSketch(q).ok, "a negative distance swaps the side and shows positive");
                check(std::abs(extruded(q, "negative distance") - 20) < 1e-6, "the swapped side is outward");
                skAddConstraint(q, ConType::Distance, findEntity(q, rect[0])->p0, findEntity(q, rect[0])->p1, 6);
                check(solveSketch(q).ok, "resizing the source solves");
                check(std::abs(extruded(q, "offset follows") - (8 * 6 - 6 * 4)) < 1e-6, "the offset follows its source");
                Part ps; ps.variables = {{"w", "-1"}}; ps.sketches = {q};
                dimOf(ps.sketches[0])->expr = "w"; // a variable drives it as any dimension
                dimOf(ps.sketches[0])->value = 1;
                Feature fe; fe.id = "extrude1"; fe.kind = Kind::Extrude; fe.op = Op::Base; fe.sketch = "sketch1"; fe.c = 1;
                ps.features = {fe};
                Out ov = make(ps); healthy(ov, "offset from a negative variable");
                check(std::abs(ov.c.volume - (6 * 4 - 4 * 2)) < 1e-6, "a negative variable picks the other side: volume " + std::to_string(ov.c.volume));
                Part back; std::string whyLoad;
                check(parseProject(serializeProject(ps), back, &whyLoad) && back.sketches[0].offsets.size() == 1 && dimOf(back.sketches[0]) && dimOf(back.sketches[0])->expr == "w", "an offset survives saving, with its dimension");
                Sketch cut2 = q;
                skDeleteEntity(cut2, kept[0]);
                bool offsetLeft = false;
                for (const SkConstraint& c : cut2.constraints) offsetLeft = offsetLeft || c.type == ConType::OffsetCurve || c.type == ConType::OffsetEnd;
                check(cut2.offsets.empty() && !offsetLeft, "deleting a piece leaves plain curves");
                {
                    // Its dimension deleted, the distance is free: the curves stay offset, one more freedom, and a drag moves it.
                    Sketch freed = q;
                    const int dofBefore = solveSketch(freed).dof;
                    skDeleteConstraint(freed, freed.offsets[0].dim);
                    check(freed.offsets.size() == 1 && freed.offsets[0].dim == -1, "deleting an offset's dimension keeps the offset");
                    const SolveResult loose = solveSketch(freed);
                    check(loose.ok && loose.dof == dofBefore + 1, "a deleted offset dimension frees its distance: dof " + std::to_string(loose.dof));
                    const SkEntity* first = findEntity(freed, freed.offsets[0].curves[0]);
                    const SkPoint* p = findPoint(freed, first->p0);
                    // The offset's corner, pulled half a unit further from the rectangle's center: the closed offset goes
                    // outward, so that's further out on both of its sides.
                    double ox = p->x, oy = p->y;
                    {
                        std::set<int> own;
                        for (int id : freed.offsets[0].curves) if (const SkEntity* e = findEntity(freed, id)) { own.insert(e->p0); own.insert(e->p1); }
                        double cx = 0, cy = 0; int n = 0;
                        for (const SkPoint& k : freed.points) if (!own.count(k.id)) { cx += k.x; cy += k.y; ++n; }
                        if (n) { cx /= n; cy /= n; }
                        const double len = std::hypot(ox - cx, oy - cy);
                        if (len > 1e-9) { ox += (ox - cx) / len * 0.5; oy += (oy - cy) / len * 0.5; }
                    }
                    // The rectangle under it is pinned, or the drag could slide it along with its offset, the distance unchanged.
                    {
                        std::set<int> own;
                        for (int id : freed.offsets[0].curves) if (const SkEntity* e = findEntity(freed, id)) { own.insert(e->p0); own.insert(e->p1); }
                        std::vector<SkPoint> pts = freed.points;
                        for (const SkPoint& k : pts) if (!own.count(k.id)) skAddConstraint(freed, ConType::Fix, k.id, 0, k.x, k.y);
                        first = findEntity(freed, freed.offsets[0].curves[0]);
                    }
                    SkDrag drag; drag.point = first->p0; drag.x = ox; drag.y = oy;
                    const int dragged = first->p0;
                    const SolveResult moved = solveSketch(freed, &drag);
                    const SkPoint* now = findPoint(freed, dragged);
                    double held = 0;
                    for (const SkConstraint& c : freed.constraints) if (c.type == ConType::OffsetCurve) held = c.value;
                    check(moved.ok && freed.offsets[0].value > 1.01, "dragging a free offset changes its distance: " + std::to_string(freed.offsets[0].value) +
                          " (ok " + std::to_string(moved.ok) + ", point at " + std::to_string(now->x) + "," + std::to_string(now->y) + " toward " + std::to_string(ox) + "," + std::to_string(oy) + ", relation " + std::to_string(held) + ", dof " + std::to_string(moved.dof) + ")");
                    Sketch released = q;
                    int offsetRelation = 0;
                    for (const SkConstraint& c : released.constraints) if (c.type == ConType::OffsetCurve) offsetRelation = c.id;
                    skDeleteConstraint(released, offsetRelation);
                    check(released.offsets.empty() && dimOf(q) && solveSketch(released).ok, "deleting an Offset relation makes plain curves and keeps the dimension");
                    Sketch old = q; // a file from before: no dimension, the expression on the offset
                    old.constraints.erase(std::remove_if(old.constraints.begin(), old.constraints.end(), [&](const SkConstraint& c) { return c.id == old.offsets[0].dim; }), old.constraints.end());
                    old.offsets[0].dim = 0; old.offsets[0].expr = "w";
                    skApplyGroups(old);
                    check(dimOf(old) && dimOf(old)->expr == "w" && old.offsets[0].expr.empty(), "an old offset gets its dimension, with its expression");
                }

                Sketch circle; circle.id = "sketch1";
                int cc = skAddPoint(circle, 0, 0);
                int ring = skAddCircle(circle, cc, 2);
                check(skAddOffset(circle, {ring}, 1, nullptr) != 0, "a circle is offset");
                check(std::abs(extruded(circle, "circle offset") - kPi * 5) < 0.02 * kPi * 5, "a circle goes outward");

                Sketch slot; slot.id = "sketch1"; // tangent corners between lines and arcs
                int sa = skAddPoint(slot, 0, 0), sb = skAddPoint(slot, 4, 0);
                std::vector<int> pieces = skAddSlot(slot, sa, sb, 1);
                check(skAddOffset(slot, {pieces[1], pieces[2], pieces[3], pieces[4]}, 0.5, &whyNot) != 0, "a slot is offset: " + whyNot);
                dofIs(slot, 5, "an offset slot");
                const double ringArea = 2 * 1.5 * 4 + kPi * 1.5 * 1.5 - (2 * 4 + kPi);
                check(std::abs(extruded(slot, "slot offset") - ringArea) < 0.03 * ringArea, "a slot's offset rounds its ends");

                Sketch open; open.id = "sketch1"; // an open chain: its ends stay straight out from the source's
                int o0 = skAddPoint(open, 0, 0), o1 = skAddPoint(open, 2, 0), o2 = skAddPoint(open, 2, 2);
                std::vector<int> leg = {skAddLine(open, o0, o1), skAddLine(open, o1, o2)};
                check(skConnectedCurves(open, leg[0]).size() == 2, "a click finds everything joined");
                check(skAddOffset(open, leg, 0.5, &whyNot) != 0, "an open chain is offset: " + whyNot);
                dofIs(open, 6, "an offset open chain");
                SkDrag pull{o0, -1, 0};
                check(solveSketch(open, &pull).ok, "dragging the source of an open chain solves");
            }
            {
                // Ellipses and free curves become real faces, watertight, and keep their names.
                Sketch el; el.id = "sketch1";
                int ec = skAddPoint(el, 0, 0), ea = skAddPoint(el, 3, 0);
                int ellipse = skAddEllipse(el, ec, ea, 1);
                dofIs(el, 5, "an ellipse");
                const double ellipseArea = extruded(el, "ellipse");
                check(std::abs(ellipseArea - kPi * 3) < 0.03 * kPi * 3, "an ellipse's area: " + std::to_string(ellipseArea));
                {
                    Part pe0; pe0.sketches = {el};
                    Feature fe0; fe0.id = "extrude1"; fe0.kind = Kind::Extrude; fe0.op = Op::Base; fe0.sketch = "sketch1"; fe0.c = 1; fe0.sides = 12;
                    pe0.features = {fe0};
                    Out twelve = make(pe0);
                    healthy(twelve, "ellipse with 12 sides");
                    int wall = rootTris(twelve, "extrude1/side/e" + std::to_string(ellipse));
                    check(wall == 24, "an ellipse wall obeys its side count: 12 sides make 24 triangles, got " + std::to_string(wall));
                }
                Sketch tall = el; // its second radius above its first
                for (SkEntity& e : tall.entities) if (e.id == ellipse) e.r = 5;
                check(std::abs(extruded(tall, "tall ellipse") - kPi * 15) < 0.03 * kPi * 15, "an ellipse whose other axis is longer");
                check(skSmartDimension(el, {ellipse}) != 0, "an ellipse you drew can be dimensioned");
                Sketch withHole; withHole.id = "sketch1";
                std::vector<int> plate = skAddRectangle(withHole, -5, -5, 5, 5);
                (void)plate;
                int hc = skAddPoint(withHole, 0, 0), ha = skAddPoint(withHole, 3, 0);
                skAddEllipse(withHole, hc, ha, 1);
                const double holed = extruded(withHole, "ellipse hole");
                check(std::abs(holed - (100 - kPi * 3)) < 0.5, "an ellipse cuts a hole: " + std::to_string(holed));

                auto controlProfile = [&](SkType type) { // a curve closed by a straight line
                    Sketch c; c.id = "sketch1";
                    std::vector<int> pts = {skAddPoint(c, 0, 0), skAddPoint(c, 1, 3), skAddPoint(c, 3, 3), skAddPoint(c, 4, 0)};
                    check(skAddControlCurve(c, type, pts) != 0, "a control curve is made");
                    skAddLine(c, pts.back(), pts.front());
                    return c;
                };
                Sketch bz = controlProfile(SkType::Bezier);
                dofIs(bz, 8, "a Bezier closed by a line");
                const double bezierArea = extruded(bz, "bezier profile");
                check(std::abs(bezierArea - 6.3) < 0.2, "a Bezier's area, exactly 6.3 for these points: " + std::to_string(bezierArea));
                Sketch nu = controlProfile(SkType::Nurbs);
                extruded(nu, "nurbs profile");
                Sketch five; five.id = "sketch1";
                std::vector<int> pts5 = {skAddPoint(five, 0, 0), skAddPoint(five, 1, 2), skAddPoint(five, 3, 3), skAddPoint(five, 5, 2), skAddPoint(five, 6, 0)};
                skAddControlCurve(five, SkType::Nurbs, pts5);
                skAddLine(five, pts5.back(), pts5.front());
                extruded(five, "nurbs of five points");
                std::vector<std::pair<double, double>> curve;
                skCurvePolyline(five, five.entities[0], curve);
                check(std::hypot(curve.front().first, curve.front().second) < 1e-9 && std::hypot(curve.back().first - 6, curve.back().second) < 1e-9, "a NURBS curve reaches both its ends");
                check(skAddControlCurve(five, SkType::Bezier, {pts5[0], pts5[1]}) == 0, "a curve needs three control points");

                // Clicking a curve adds a control point and keeps its shape: exactly for a Bezier, nearly for a NURBS.
                auto shapeKept = [&](SkType type, int held) {
                    Sketch c; c.id = "sketch1";
                    std::vector<int> pts = {skAddPoint(c, 0, 0), skAddPoint(c, 1, 3), skAddPoint(c, 3, 3), skAddPoint(c, 5, 2), skAddPoint(c, 6, 0)};
                    const int id = skAddControlCurve(c, type, pts);
                    if (held) skAddConstraint(c, ConType::Fix, pts[held], 0, findPoint(c, pts[held])->x, findPoint(c, pts[held])->y);
                    std::vector<std::pair<double, double>> before, after;
                    skCurvePolyline(c, c.entities[0], before);
                    const SkPoint heldBefore = held ? *findPoint(c, pts[held]) : SkPoint{};
                    const std::pair<double, double> mid = before[before.size() / 3];
                    const int added = skInsertControlPoint(c, id, mid.first + 0.01, mid.second);
                    check(added != 0 && c.entities[0].ctrl.size() == 4, "a control point is added to the curve");
                    check(std::find(c.entities[0].ctrl.begin(), c.entities[0].ctrl.end(), added) != c.entities[0].ctrl.end(), "the new point is one of its controls");
                    skCurvePolyline(c, c.entities[0], after);
                    double worst = 0; // how far the new curve strays from the old one
                    for (const auto& q : after) {
                        double best = 1e300;
                        for (size_t k = 0; k + 1 < before.size(); ++k) {
                            const double dx = before[k + 1].first - before[k].first, dy = before[k + 1].second - before[k].second, l = dx * dx + dy * dy;
                            const double t = l > 0 ? std::clamp(((q.first - before[k].first) * dx + (q.second - before[k].second) * dy) / l, 0.0, 1.0) : 0;
                            best = std::min(best, std::hypot(before[k].first + t * dx - q.first, before[k].second + t * dy - q.second));
                        }
                        worst = std::max(worst, best);
                    }
                    if (held) { const SkPoint* p = findPoint(c, pts[held]); check(p->x == heldBefore.x && p->y == heldBefore.y, "a fixed control point stays put"); }
                    return worst;
                };
                const double bezierStray = shapeKept(SkType::Bezier, 0), nurbsStray = shapeKept(SkType::Nurbs, 0), heldStray = shapeKept(SkType::Nurbs, 2);
                check(bezierStray < 1e-3, "a Bezier keeps its shape exactly: " + std::to_string(bezierStray));
                check(nurbsStray < 0.08, "a NURBS keeps its shape closely: " + std::to_string(nurbsStray));
                check(heldStray < 0.3, "a NURBS with a fixed point keeps its shape roughly: " + std::to_string(heldStray));
                {
                    Sketch c; c.id = "sketch1";
                    std::vector<int> many;
                    for (int i = 0; i < 25; ++i) many.push_back(skAddPoint(c, i, i % 2));
                    const int id = skAddControlCurve(c, SkType::Bezier, many);
                    check(skInsertControlPoint(c, id, 5, 0.5) == 0, "a Bezier takes no more than 25 control points");
                }

                // Joined smoothly: a line along the first control leg stays tangent as that leg moves.
                Sketch tan; tan.id = "sketch1";
                std::vector<int> t3 = {skAddPoint(tan, 0, 0), skAddPoint(tan, 1, 1), skAddPoint(tan, 2, 0)};
                int bez = skAddControlCurve(tan, SkType::Bezier, t3);
                int lead = skAddPoint(tan, -2, 0);
                int leadLine = skAddLine(tan, lead, t3[0]);
                skAddConstraint(tan, ConType::Tangent, leadLine, bez);
                check(solveSketch(tan).ok, "a line tangent to a Bezier at their joint solves");
                const SkPoint* j0 = findPoint(tan, t3[0]); const SkPoint* j1 = findPoint(tan, t3[1]); const SkPoint* j2 = findPoint(tan, lead);
                check(std::abs((j1->x - j0->x) * (j0->y - j2->y) - (j1->y - j0->y) * (j0->x - j2->x)) < 1e-6, "the control leg lines up with the line");
                int onCurve = skAddPoint(tan, 1, 0.5);
                skAddConstraint(tan, ConType::PointOnEntity, onCurve, bez);
                check(solveSketch(tan).ok, "a point held on a Bezier solves");

                // A Bezier and a circle it isn't joined to (the user's report): tangent along the curve, then at an end held on it.
                {
                    Sketch bc; bc.id = "sketch1";
                    const int center = skAddPoint(bc, 0, 0);
                    const int circle = skAddCircle(bc, center, 1);
                    skAddConstraint(bc, ConType::Fix, center, 0, 0, 0);
                    skAddConstraint(bc, ConType::Radius, circle, 0, 1);
                    std::vector<int> arch = {skAddPoint(bc, -3, 2), skAddPoint(bc, 0, 1.5), skAddPoint(bc, 3, 2)};
                    const int curve = skAddControlCurve(bc, SkType::Bezier, arch);
                    skAddConstraint(bc, ConType::Tangent, curve, circle);
                    check(solveSketch(bc).ok, "a Bezier tangent to a circle it isn't joined to solves");
                    std::vector<std::pair<double, double>> control, line;
                    for (int p : skControlIds(*findEntity(bc, curve))) control.push_back({findPoint(bc, p)->x, findPoint(bc, p)->y});
                    skControlCurve(SkType::Bezier, control, 2000, line);
                    double least = 1e300;
                    for (const auto& [x, y] : line) least = std::min(least, std::hypot(x, y));
                    check(std::abs(least - 1) < 1e-3, "the Bezier just touches the circle, nearest " + std::to_string(least));

                    Sketch be; be.id = "sketch1";
                    const int c2 = skAddPoint(be, 0, 0);
                    const int round = skAddCircle(be, c2, 1);
                    skAddConstraint(be, ConType::Fix, c2, 0, 0, 0);
                    skAddConstraint(be, ConType::Radius, round, 0, 1);
                    std::vector<int> leg = {skAddPoint(be, 1, 0), skAddPoint(be, 1.5, 1), skAddPoint(be, 3, 1)};
                    const int out = skAddControlCurve(be, SkType::Bezier, leg);
                    skAddConstraint(be, ConType::PointOnEntity, leg[0], round);
                    skAddConstraint(be, ConType::Tangent, out, round);
                    check(solveSketch(be).ok, "a Bezier tangent to a circle at an end held on it solves");
                    const SkPoint* e0 = findPoint(be, leg[0]); const SkPoint* e1 = findPoint(be, leg[1]);
                    const double radial = ((e1->x - e0->x) * e0->x + (e1->y - e0->y) * e0->y) / std::max(std::hypot(e1->x - e0->x, e1->y - e0->y) * std::hypot(e0->x, e0->y), 1e-12);
                    check(std::abs(radial) < 1e-6 && std::abs(std::hypot(e0->x, e0->y) - 1) < 1e-6, "its first leg is square to the radius where it leaves the circle: " + std::to_string(radial));

                    Sketch bl; bl.id = "sketch1";
                    const int la = skAddPoint(bl, -5, 0), lb = skAddPoint(bl, 5, 0);
                    const int floor = skAddLine(bl, la, lb);
                    skAddConstraint(bl, ConType::Fix, la, 0, -5, 0);
                    skAddConstraint(bl, ConType::Fix, lb, 0, 5, 0);
                    std::vector<int> hump = {skAddPoint(bl, -2, 2), skAddPoint(bl, 0, 0.5), skAddPoint(bl, 2, 2)};
                    const int valley = skAddControlCurve(bl, SkType::Bezier, hump);
                    skAddConstraint(bl, ConType::Tangent, floor, valley);
                    check(solveSketch(bl).ok, "a Bezier tangent to a line it isn't joined to solves");
                    control.clear(); line.clear();
                    for (int p : skControlIds(*findEntity(bl, valley))) control.push_back({findPoint(bl, p)->x, findPoint(bl, p)->y});
                    skControlCurve(SkType::Bezier, control, 2000, line);
                    least = 1e300;
                    for (const auto& q : line) least = std::min(least, q.second);
                    check(std::abs(least) < 1e-3, "the Bezier just touches the line, lowest " + std::to_string(least));
                }

                // The pen's segments, as in Figma: a closed path with a corner, a straight side and a smooth point.
                {
                    Sketch pen; pen.id = "sketch1";
                    const int a = skAddPoint(pen, 0, 0), b = skAddPoint(pen, 4, 0), c = skAddPoint(pen, 4, 4);
                    const int hb = skAddPoint(pen, 4, -1), hbOut = skAddPoint(pen, 4, 1); // b's handles, either side
                    const int s1 = skAddBezierSegment(pen, a, 0, hb, b);   // a corner at a, a handle arriving at b
                    const int s2 = skAddBezierSegment(pen, b, hbOut, 0, c);
                    const int s3 = skAddBezierSegment(pen, c, 0, 0, a);   // no handles: straight
                    check(skControlIds(*findEntity(pen, s3)).size() == 2, "a segment without handles is two points: straight");
                    check(skControlIds(*findEntity(pen, s1)).size() == 3, "a segment with one handle is a quadratic");
                    skAddConstraint(pen, ConType::Tangent, s1, s2);
                    skAddConstraint(pen, ConType::Equal, hb, hbOut); // equal handles: between the handle points
                    check(solveSketch(pen).ok, "a mirrored point solves");
                    SkDrag d{hbOut, 5, 2, b};
                    solveSketch(pen, &d);
                    check(solveSketch(pen).ok, "a handle dragged on a mirrored point solves");
                    const SkPoint* B = findPoint(pen, b); const SkPoint* in = findPoint(pen, hb); const SkPoint* out = findPoint(pen, hbOut);
                    const double ix = in->x - B->x, iy = in->y - B->y, ox = out->x - B->x, oy = out->y - B->y;
                    check(std::abs(ix * oy - iy * ox) < 1e-6 && ix * ox + iy * oy < 0, "the other handle stays opposite");
                    check(std::abs(std::hypot(ix, iy) - std::hypot(ox, oy)) < 1e-6, "and as long");
                    check(std::hypot(B->x - 4, B->y) < 0.05, "its point stays where it is");
                    std::vector<std::array<double, 9>> fill;
                    check(skProfileTriangles(pen, 1, fill) && !fill.empty(), "a closed pen path is a profile");
                    std::vector<std::pair<double, double>> before, after1, after2;
                    skCurvePolyline(pen, *findEntity(pen, s2), before);
                    const int mid = skSplitBezier(pen, s2, 4.6, 2.0);
                    check(mid != 0 && pen.entities.size() == 4, "a click on a segment splits it in two");
                    skCurvePolyline(pen, *findEntity(pen, s2), after1);
                    skCurvePolyline(pen, pen.entities.back(), after2);
                    double stray = 0;
                    for (const auto& q : before) {
                        double best = 1e300;
                        for (const auto* line : {&after1, &after2}) for (const auto& r : *line) best = std::min(best, std::hypot(q.first - r.first, q.second - r.second));
                        stray = std::max(stray, best);
                    }
                    check(stray < 0.05, "the two halves keep its shape: " + std::to_string(stray));
                    check(solveSketch(pen).ok, "and still solve");
                    skRemoveBezierHandle(pen, hb);
                    check(findEntity(pen, s1)->ctrl[1] == b && !findPoint(pen, hb), "a handle taken back into its point is gone");
                    int joints = 0;
                    for (const SkConstraint& k : pen.constraints) if ((k.type == ConType::Tangent && (k.a == s1 || k.b == s1)) || (k.type == ConType::Equal && (k.a == hb || k.b == hb))) ++joints;
                    check(joints == 0, "and so are the joints it was part of");
                    check(solveSketch(pen).ok, "the path still solves without it");
                }
                { // an equation curve's Location: X, Y and Z move it, from the sketch's origin or from a point it follows
                    Sketch q; q.id = "sketch1";
                    const int id = skAddEquationCurve(q, "t", "t * t", "0", "1");
                    Part pe; pe.sketches = {q};
                    SkEntity& e = pe.sketches[0].entities.back();
                    std::vector<double> at, zs;
                    std::string why;
                    e.eqParams["ox"] = "2"; e.eqParams["oy"] = "-1"; e.eqParams["oz"] = "0.5";
                    check(equationSamples(pe, e, at, &why, &zs, &pe.sketches[0]) && std::abs(at[0] - 2) < 1e-12 && std::abs(at[1] + 1) < 1e-12 && !zs.empty() && std::abs(zs[0] - 0.5) < 1e-12,
                          "Location X, Y and Z move an equation curve: " + why);
                    const int anchor = skAddPoint(pe.sketches[0], 4, 3);
                    SkEntity& f = *const_cast<SkEntity*>(findEntity(pe.sketches[0], id));
                    f.eqParams["at"] = std::to_string(anchor); f.eqParams["ox"] = "0"; f.eqParams["oy"] = "1"; f.eqParams.erase("oz");
                    check(equationSamples(pe, f, at, &why, &zs, &pe.sketches[0]) && std::abs(at[0] - 4) < 1e-12 && std::abs(at[1] - 4) < 1e-12 && zs.empty(), "from a point, the curve follows it");
                    Sketch spiral; spiral.id = "sketch1";
                    skAddShapedCurve(spiral, kSkShapeSpiral, 3, -2, 4);
                    check(spiral.entities.back().eqParams["ox"] == "3" && spiral.entities.back().eqParams["oy"] == "-2", "a new spiral's center is its Location");
                }
                { // dragging an edge, as SolidWorks does: only across itself, its neighbours keeping their directions
                    Sketch q; q.id = "sketch1";
                    const int a = skAddPoint(q, 0, 0), b = skAddPoint(q, 4, 0), c = skAddPoint(q, 4, 4), d = skAddPoint(q, 0, 2);
                    skAddLine(q, a, b);
                    const int right = skAddLine(q, b, c);
                    skAddLine(q, c, d); // slanted, up from (0, 2) to (4, 4)
                    skAddLine(q, d, a);
                    std::map<int, std::pair<double, double>> at;
                    for (const SkPoint& p : q.points) at[p.id] = {p.x, p.y};
                    SkDrag drag = skLineDrag(q, right, at, 2, 3); // dragged right and up: only the right part counts
                    check(solveSketch(q, &drag).ok, "a dragged edge solves");
                    const SkPoint* B = findPoint(q, b); const SkPoint* C = findPoint(q, c); const SkPoint* A = findPoint(q, a); const SkPoint* D = findPoint(q, d);
                    check(std::abs(B->x - 6) < 1e-6 && std::abs(C->x - 6) < 1e-6, "the vertical edge moves across itself, by the cursor's sideways move");
                    check(std::abs(B->y) < 1e-6, "its end on the level edge doesn't go up with the cursor");
                    check(std::abs(C->y - 5) < 1e-6, "its end on the slanted edge slides along that edge's line: " + std::to_string(C->y));
                    check(std::hypot(A->x, A->y) < 1e-6 && std::hypot(D->x, D->y - 2) < 1e-6, "the far side stays put");
                }
                { // relation states: fine, said twice (yellow), or impossible (red)
                    Sketch r; r.id = "sketch1";
                    std::vector<int> lines = skAddRectangle(r, 0, 0, 4, 2);
                    skAddConstraint(r, ConType::Horizontal, lines[0]);
                    skAddConstraint(r, ConType::Horizontal, lines[2]);
                    skAddConstraint(r, ConType::Vertical, lines[1]);
                    const int dim = skAddConstraint(r, ConType::Distance, findEntity(r, lines[0])->p0, findEntity(r, lines[0])->p1, 4);
                    SolveResult fine = solveSketch(r);
                    check(fine.ok && fine.redundant.empty() && fine.conflicting.empty(), "a rectangle with its relations has none redundant: " + std::to_string(fine.redundant.size()));
                    const int twice = skAddConstraint(r, ConType::Parallel, lines[0], lines[2]);
                    SolveResult again = solveSketch(r);
                    check(again.ok && again.redundant.size() == 1 && again.redundant[0] == twice, "Parallel on two lines already horizontal is redundant, and only it");
                    skDeleteConstraint(r, twice);
                    const int other = skAddConstraint(r, ConType::Distance, findEntity(r, lines[0])->p0, findEntity(r, lines[0])->p1, 5);
                    SolveResult clash = solveSketch(r);
                    check(!clash.ok && std::find(clash.conflicting.begin(), clash.conflicting.end(), other) != clash.conflicting.end() && std::find(clash.redundant.begin(), clash.redundant.end(), dim) == clash.redundant.end(), "a second, different length can't be met");
                    Sketch bz; bz.id = "sketch1";
                    const int a0 = skAddPoint(bz, 0, 0), a1 = skAddPoint(bz, 4, 0);
                    const int seg = skAddBezierSegment(bz, a0, skAddPoint(bz, 1, 2), skAddPoint(bz, 3, 2), a1);
                    std::vector<std::pair<double, double>> along;
                    skCurvePolyline(bz, *findEntity(bz, seg), along);
                    const int on = skAddPoint(bz, along[40].first, along[40].second);
                    skAddConstraint(bz, ConType::PointOnEntity, on, seg);
                    SolveResult held = solveSketch(bz);
                    check(held.ok && held.redundant.empty(), "a point on a Bezier isn't taken for redundant");
                }
                { // dragging: a line slides whole, and dimensions hold wherever the cursor goes
                    Sketch d; d.id = "sketch1";
                    const int o = skAddPoint(d, 0, 0), a = skAddPoint(d, 2, 1), b = skAddPoint(d, 6, 1);
                    skAddConstraint(d, ConType::Fix, o, 0, 0, 0);
                    const int line = skAddLine(d, a, b);
                    skAddConstraint(d, ConType::Horizontal, line);
                    skAddConstraint(d, ConType::Distance, a, b, 4);
                    check(solveSketch(d).ok, "a dimensioned line solves");
                    SkDrag slide{a, 3, 3};
                    slide.more.push_back({b, 7, 3});
                    check(solveSketch(d, &slide).ok, "sliding it solves");
                    const SkPoint* A = findPoint(d, a); const SkPoint* B = findPoint(d, b);
                    check(std::hypot(A->x - 3, A->y - 3) < 1e-6 && std::hypot(B->x - 7, B->y - 3) < 1e-6, "both ends move by the same amount: the line slides, keeping its length");
                    skAddConstraint(d, ConType::HDistance, o, a, 3);
                    skAddConstraint(d, ConType::VDistance, o, a, 3);
                    check(solveSketch(d).ok, "fully dimensioned, it solves");
                    SkDrag away{b, 20, -5};
                    const SolveResult r = solveSketch(d, &away);
                    A = findPoint(d, a); B = findPoint(d, b);
                    check(r.ok && std::hypot(A->x - 3, A->y - 3) < 1e-6 && std::abs(std::hypot(B->x - A->x, B->y - A->y) - 4) < 1e-6 && std::abs(B->y - 3) < 1e-6, "a drag can't take it off its dimensions");
                }
                { // two segments closing on each other share both ends: the joint is where the first ends and the second starts
                    Sketch lens; lens.id = "sketch1";
                    const int a = skAddPoint(lens, 0, 0), b = skAddPoint(lens, 4, 0);
                    const int s1 = skAddBezierSegment(lens, a, skAddPoint(lens, 1, 2), skAddPoint(lens, 4, 2), b);
                    const int s2 = skAddBezierSegment(lens, b, skAddPoint(lens, 4, -2), skAddPoint(lens, 1, -2), a);
                    check(skJointOf(*findEntity(lens, s1), *findEntity(lens, s2)) == b && skJointOf(*findEntity(lens, s2), *findEntity(lens, s1)) == a, "a joint's end follows the order of its two segments");
                    skAddConstraint(lens, ConType::Tangent, s1, s2);
                    skAddConstraint(lens, ConType::Equal, s1, s2); // as an older file has it: skUpgradeSketch moves it to the handles at b
                    skUpgradeSketch(lens);
                    const SkConstraint& moved = lens.constraints.back();
                    check(moved.type == ConType::Equal && moved.a == findEntity(lens, s1)->ctrl[1] && moved.b == findEntity(lens, s2)->ctrl[0], "an older file's equal segments become equal handles at their joint");
                    const double before = findPoint(lens, findEntity(lens, s1)->ctrl[0])->y;
                    check(solveSketch(lens).ok, "a lens with one smooth point solves");
                    check(std::abs(findPoint(lens, findEntity(lens, s1)->ctrl[0])->y - before) < 1e-9, "its corner's handles stay as they were");
                }

                // An equation curve follows a variable, closed here by a line.
                Sketch eq; eq.id = "sketch1";
                int eqId = skAddEquationCurve(eq, "t", "h * sin(t * 18)", "0", "10");
                const SkEntity* eqEntity = findEntity(eq, eqId);
                skAddLine(eq, eqEntity->p1, eqEntity->p0);
                Part pe; pe.variables = {{"h", "2"}}; pe.sketches = {eq};
                Feature fe2; fe2.id = "extrude1"; fe2.kind = Kind::Extrude; fe2.op = Op::Base; fe2.sketch = "sketch1"; fe2.c = 1;
                pe.features = {fe2};
                Out oe = make(pe); healthy(oe, "equation curve");
                const double hump = 2 * 2 * 10 / kPi; // the area under half a sine
                check(std::abs(oe.c.volume - hump) < 0.07 * hump, "an equation curve's area, faceted at 15 degrees a column: " + std::to_string(oe.c.volume));
                pe.variables[0].expr = "3";
                Out oe2 = make(pe); healthy(oe2, "equation curve at another height");
                check(std::abs(oe2.c.volume - hump * 1.5) < 0.07 * hump * 1.5, "an equation curve follows its variable: " + std::to_string(oe2.c.volume));
                SkEntity bad = *findEntity(pe.sketches[0], eqId);
                bad.eqX = "nosuchname";
                std::vector<double> none;
                std::string badWhy;
                check(!equationSamples(pe, bad, none, &badWhy) && !badWhy.empty(), "a bad equation is reported: " + badWhy);
                bad.eqX = "t"; bad.eqT1 = "-1";
                check(!equationSamples(pe, bad, none, &badWhy), "t has to run upward");

                // A spiral and a helix: equation curves written from their settings.
                {
                    Sketch sp; sp.id = "sketch1";
                    const int spiral = skAddShapedCurve(sp, kSkShapeSpiral, 1, 2, 4); // pitch 1, 3 turns by default
                    Part ps; ps.sketches = {sp};
                    std::string why;
                    check(resolveParameters(ps, &why), "a spiral resolves: " + why);
                    const SkEntity* e = findEntity(ps.sketches[0], spiral);
                    const size_t last = e->eqSamples.size() - 2;
                    check(std::abs(e->eqSamples[0] - 3) < 1e-9 && std::abs(e->eqSamples[1] - 2) < 1e-9, "a spiral starts at its start radius from its center");
                    check(std::abs(std::hypot(e->eqSamples[last] - 1, e->eqSamples[last + 1] - 2) - 5) < 1e-6, "a spiral grows by its pitch each turn: 2 + 3 * 1");
                    check(e->eqZs.empty(), "a spiral is flat");
                    check(e->eqSamples.size() / 2 >= 3 * 40, "a spiral is sampled finely enough for its turns: " + std::to_string(e->eqSamples.size() / 2));
                    SkEntity byEnd = *e; byEnd.eqParams["mode"] = "1"; byEnd.eqParams["endDiameter"] = "10"; skShapeEquations(byEnd);
                    std::vector<double> endSamples;
                    check(equationSamples(ps, byEnd, endSamples, &why) && std::abs(std::hypot(endSamples[endSamples.size() - 2] - 1, endSamples.back() - 2) - 5) < 1e-6, "a spiral by its end diameter ends there");

                    Sketch hx; hx.id = "sketch1";
                    const int helix = skAddShapedCurve(hx, kSkShapeHelix, 0, 0, 2);
                    SkEntity& h = hx.entities.back();
                    h.eqParams["turns"] = "n"; h.eqParams["pitch"] = "0.5";
                    skShapeEquations(h);
                    Part ph; ph.variables = {{"n", "10"}}; ph.sketches = {hx};
                    check(resolveParameters(ph, &why), "a helix resolves: " + why);
                    const SkEntity* he = findEntity(ph.sketches[0], helix);
                    check(!he->eqZs.empty() && std::abs(he->eqZs.back() - 5) < 1e-9 && std::abs(he->eqZs.front()) < 1e-12, "a helix rises its pitch times its turns: " + std::to_string(he->eqZs.empty() ? 0 : he->eqZs.back()));
                    check(he->eqSamples.size() / 2 >= 10 * 40, "a helix of ten turns gets enough samples: " + std::to_string(he->eqSamples.size() / 2));
                    double worst = 0;
                    for (size_t k = 0; k + 1 < he->eqSamples.size(); k += 2) worst = std::max(worst, std::abs(std::hypot(he->eqSamples[k], he->eqSamples[k + 1]) - 1));
                    check(worst < 1e-9, "a helix keeps its radius");
                    ph.variables[0].expr = "4";
                    check(resolveParameters(ph, &why) && std::abs(findEntity(ph.sketches[0], helix)->eqZs.back() - 2) < 1e-9, "a helix's turns follow a variable");
                    SkEntity byHeight = h; byHeight.eqParams["mode"] = "2"; byHeight.eqParams["height"] = "3"; skShapeEquations(byHeight);
                    std::vector<double> hs, hz;
                    check(equationSamples(ph, byHeight, hs, &why, &hz) && std::abs(hz.back() - 3) < 1e-9 && std::abs(hs[hs.size() - 2] - 1) < 1e-9, "a helix by height and pitch: 6 whole turns up to 3");
                    SkEntity tapered = h; tapered.eqParams["endDiameter"] = "4"; tapered.eqParams["flip"] = "1"; skShapeEquations(tapered);
                    check(equationSamples(ph, tapered, hs, &why, &hz) && std::abs(std::hypot(hs[hs.size() - 2], hs.back()) - 2) < 1e-9 && hz.back() < 0, "a tapered helix, reversed");

                    Part backShapes; std::string shapeWhy;
                    check(parseProject(serializeProject(ph), backShapes, &shapeWhy), "a helix saves and loads: " + shapeWhy);
                    const SkEntity* hb = findEntity(backShapes.sketches[0], helix);
                    check(hb && hb->eqShape == kSkShapeHelix && hb->eqParams == h.eqParams && hb->eqZ == h.eqZ && !hb->eqZ.empty(), "a helix keeps its settings and z through saving");

                    // A round tube swept along a helix, and a helix refused as a profile.
                    Part tube; tube.variables = {{"n", "2"}}; tube.sketches = {hx};
                    Sketch ring; ring.id = "sketch2"; ring.plane = 1; // XZ: square to where the helix starts, at x 1
                    skAddCircle(ring, skAddPoint(ring, 1, 0), 0.1);
                    tube.sketches.push_back(ring);
                    Feature coil; coil.id = "sweep1"; coil.kind = Kind::Sweep; coil.op = Op::Base; coil.sketch = "sketch2"; coil.path = "sketch1";
                    tube.features = {coil};
                    Out ot = make(tube); healthy(ot, "a sweep along a helix");
                    const double along = 2 * std::hypot(2 * kPi * 1, 0.5), tubeVolume = kPi * 0.01 * along;
                    GProp_GProps cad;
                    BRepGProp::VolumeProperties(ot.b.shape, cad);
                    check(std::abs(cad.Mass() - tubeVolume) < 0.01 * tubeVolume, "a tube along a helix has its length times its section: " + std::to_string(cad.Mass()) + " vs " + std::to_string(tubeVolume));
                    // Its mesh follows the side count both ways, round the tube and along the coil, so it stays a tube:
                    // a 24-sided polygon holds 0.955 of its circle's area.
                    check(std::abs(ot.c.volume - tubeVolume * 0.955) < 0.05 * tubeVolume, "a tube along a helix meshes close to its volume: " + std::to_string(ot.c.volume) + " of " + std::to_string(tubeVolume) + ", " + std::to_string(ot.m.polys.size()) + " faces");
                    Part flat; flat.variables = {{"n", "2"}}; flat.sketches = {hx};
                    Feature push; push.id = "extrude1"; push.kind = Kind::Extrude; push.op = Op::Base; push.sketch = "sketch1"; push.c = 1;
                    flat.features = {push};
                    Out of = make(flat);
                    check(of.c.volume < 1e-9, "a helix doesn't extrude as a profile");
                }

                // The same shapes through the other features, and a file round trip.
                Part savedCurves; savedCurves.variables = {{"h", "2"}}; savedCurves.sketches = {bz, eq};
                savedCurves.sketches[0].id = "sketch9";
                Part backCurves; std::string curveWhy;
                check(parseProject(serializeProject(savedCurves), backCurves, &curveWhy), "curves save and load: " + curveWhy);
                check(backCurves.sketches[0].entities[0].ctrl == bz.entities[0].ctrl, "control points survive saving");
                const SkEntity* eqBack = findEntity(backCurves.sketches[1], eqId);
                check(eqBack && eqBack->eqY == "h * sin(t * 18)" && eqBack->eqT1 == "10", "an equation survives saving");
                Sketch killed = bz;
                skDeletePoint(killed, killed.entities[0].ctrl[0]);
                check(killed.entities.size() == 1, "deleting a control point removes its curve");
                check(!skTrim(bz, bz.entities[0].id, 1, 1), "free curves aren't trimmed yet, and it says so instead of breaking");
                std::string offsetWhy;
                check(!skAddOffset(bz, {bz.entities[0].id}, 1, &offsetWhy) && !offsetWhy.empty(), "offsetting a free curve is refused with a reason");

                // Revolve an ellipse off to one side, for a surface the mesher hasn't had before.
                Sketch rev; rev.id = "sketch1";
                int rc = skAddPoint(rev, 5, 0), ra = skAddPoint(rev, 7, 0), a0 = skAddPoint(rev, 0, -3), a1 = skAddPoint(rev, 0, 3);
                skAddEllipse(rev, rc, ra, 1);
                int axis = skAddLine(rev, a0, a1);
                for (SkEntity& e : rev.entities) if (e.id == axis) e.construction = true;
                Part pr; pr.sketches = {rev};
                Feature fr; fr.id = "revolve1"; fr.kind = Kind::Revolve; fr.op = Op::Base; fr.sketch = "sketch1"; fr.axis = axis; fr.c = 360;
                pr.features = {fr};
                Out orv = make(pr);
                if (orv.b.ok) healthy(orv, "revolved ellipse");
                check(orv.b.ok, "an ellipse revolves: " + orv.b.error);
            }
            {
                // The rollback bar: features under it don't build, and it stays under the same ones.
                Part rp = makeRollbackPart();
                Out full = make(rp);
                healthy(full, "before rolling back");
                rp.rollback = 1;
                Out rolled = make(rp);
                healthy(rolled, "rolled back");
                check(rolled.b.ok && hasRoot(rolled, face(rp, "box1", "top")) == hasRoot(full, face(rp, "box1", "top")) && full.c.volume > rolled.c.volume + 1e-6, "the feature under the bar is off: " + std::to_string(rolled.c.volume) + " against " + std::to_string(full.c.volume));
                Part rb; std::string rbWhy;
                check(parseProject(serializeProject(rp), rb, &rbWhy) && rb.rollback == 1, "the bar's place survives saving");
                Part nobar = makeRollbackPart();
                Part rbFull; check(parseProject(serializeProject(nobar), rbFull, &rbWhy) && rbFull.rollback == -1, "no bar stays no bar");
                rp.rollback = 2;
                deleteFeature(rp, rp.features[0].id);
                check(rp.rollback == 1, "deleting a feature above the bar moves it up with them");
            }
            Part saved = p;
            Part loaded;
            std::string why;
            check(parseProject(serializeProject(saved), loaded, &why) && loaded.sketches[0].polygons.size() == 1 && loaded.sketches[0].polygons[0].sidesExpr == "n" && loaded.sketches[0].polygons[0].lines == first, "a polygon survives saving");
        }
    }
    {
        // A line and a circle: trimming either piece, including the middle.
        Sketch s; s.id = "t";
        int l = skAddLine(s, skAddPoint(s, -2, 0), skAddPoint(s, 2, 0));
        int c = skAddCircle(s, skAddPoint(s, 0, 0), 1);
        check(skTrim(s, l, 0, 0), "the middle of a line is trimmed");
        check(s.entities.size() == 3, "the line became two, got " + std::to_string(s.entities.size()));
        check(skTrim(s, c, 0, 1), "a circle crossed twice is trimmed");
        const SkEntity* arc = findEntity(s, c);
        check(arc && arc->type == SkType::Arc, "the circle became an arc");
        double t = 0;
        if (arc) {
            const SkPoint* p1 = findPoint(s, arc->p1); const SkPoint* p2 = findPoint(s, arc->p2); const SkPoint* cc = findPoint(s, arc->p0);
            double a0 = std::atan2(p1->y - cc->y, p1->x - cc->x), a1 = std::atan2(p2->y - cc->y, p2->x - cc->x);
            t = a1 - a0; if (t <= 0) t += 2 * 3.14159265358979;
            check(std::abs(t - 3.14159265358979) < 1e-6, "what's left is the half away from the click");
            double mid = a0 + t / 2;
            check(std::sin(mid) < -0.9, "the kept half is the lower one");
        }
        check(solveSketch(s).ok, "the trimmed sketch solves");
        Sketch alone; alone.id = "a";
        int lone = skAddLine(alone, skAddPoint(alone, 0, 0), skAddPoint(alone, 1, 0));
        check(skTrim(alone, lone, 0.5, 0) && alone.entities.empty() && alone.points.empty(), "a curve with no crossings is deleted, with its points");
        check(!skTrim(alone, 999, 0, 0), "trimming nothing does nothing");
        // An end piece: only the part past the crossing goes.
        Sketch t2; t2.id = "b";
        int h = skAddLine(t2, skAddPoint(t2, 0, 0), skAddPoint(t2, 4, 0));
        skAddLine(t2, skAddPoint(t2, 1, -1), skAddPoint(t2, 1, 1));
        check(skTrim(t2, h, 3, 0), "the end of a line is trimmed");
        const SkEntity* kept = findEntity(t2, h);
        check(kept && std::abs(findPoint(t2, kept->p1)->x - 1) < 1e-9 && std::abs(findPoint(t2, kept->p0)->x) < 1e-9, "the line now stops at the crossing");
        // An arc split in its middle stays on its circle.
        Sketch t3; t3.id = "c";
        int cen = skAddPoint(t3, 0, 0), arcId = skAddArc(t3, cen, skAddPoint(t3, 1, 0), skAddPoint(t3, -1, 0));
        skAddLine(t3, skAddPoint(t3, 0.5, -1), skAddPoint(t3, 0.5, 2));
        skAddLine(t3, skAddPoint(t3, -0.5, -1), skAddPoint(t3, -0.5, 2));
        check(skTrim(t3, arcId, 0, 1), "the middle of an arc is trimmed");
        check(t3.entities.size() == 4 && solveSketch(t3).ok, "the arc became two that solve");
    }
}

// A sketch like the user's slow ones: `rows` rectangles with their sizes, the top corners filleted with linked radii,
// all mirrored about an axis, and a hole patterned along and around.
static Sketch heavySketch(int rows) {
    Sketch s; s.id = "heavy";
    const int a0 = skAddPoint(s, 0, -40), a1 = skAddPoint(s, 0, 40);
    const int axis = skAddLine(s, a0, a1);
    skAddConstraint(s, ConType::Vertical, axis);
    std::vector<int> curves;
    int link = 0;
    for (int i = 0; i < rows; ++i) {
        const double x0 = 2 + i * 7, y0 = (i % 3) * 2.0;
        std::vector<int> L = skAddRectangle(s, x0, y0, x0 + 5, y0 + 4);
        const int pa = findEntity(s, L[0])->p0, pb = findEntity(s, L[0])->p1, pc = findEntity(s, L[1])->p1, pd = findEntity(s, L[2])->p1;
        skAddConstraint(s, ConType::HDistance, pa, pb, 5);
        skAddConstraint(s, ConType::VDistance, pb, pc, 4);
        curves.insert(curves.end(), L.begin(), L.end());
        for (int corner : {pc, pd}) {
            double size = 0.8;
            SkCornerBlend made;
            std::string why;
            if (skCornerBlend(s, corner, false, size, link, made, &why)) { curves.push_back(made.curve); if (!link) link = made.size; }
        }
    }
    std::string why;
    std::vector<int> mirrored = skMirror(s, curves, axis, &why);
    const int c = skAddPoint(s, 4, 20);
    const int hole = skAddCircle(s, c, 0.5);
    skAddConstraint(s, ConType::Radius, hole, 0, 0.5);
    skAddPattern(s, {hole}, false, 0, 8, 3, &why);
    const int c2 = skAddPoint(s, 20, 25);
    const int hole2 = skAddCircle(s, skAddPoint(s, 23, 25), 0.4);
    skAddPattern(s, {hole2}, true, c2, 10, 360, &why);
    return s;
}
// What could move, found the slow way the app once used: pulling the point a little each way and seeing if it follows.
static bool movesWhenDragged(const Sketch& s, int point) {
    const SkPoint* p = findPoint(s, point);
    for (auto [dx, dy] : {std::pair<double, double>{0.01, 0}, {0, 0.01}}) {
        Sketch moved = s;
        SkDrag drag{point, p->x + dx, p->y + dy};
        if (!solveSketch(moved, &drag).ok) continue;
        const SkPoint* q = findPoint(moved, point);
        if (q && std::hypot(q->x - p->x, q->y - p->y) > 0.001) return true;
    }
    return false;
}
static void sketchSpeedTests() {
    std::puts("[K] Sketch solver speed and what can still move");
    { // The solver's free list agrees with dragging each point, on a sketch with fillets, linked radii, a mirror and patterns.
        Sketch s = heavySketch(3);
        SolveResult r = solveSketch(s);
        check(r.ok, "heavy sketch (3 rows) solves");
        std::set<int> copies;
        for (const SkPattern& p : s.patterns) copies.insert(p.points.begin(), p.points.end());
        int disagree = 0, loose = 0;
        std::string first;
        for (const SkPoint& p : s.points) {
            if (copies.count(p.id)) continue;
            const bool listed = std::binary_search(r.free.begin(), r.free.end(), p.id), drags = movesWhenDragged(s, p.id);
            loose += listed;
            if (listed != drags) { ++disagree; if (first.empty()) first = "point " + std::to_string(p.id) + (listed ? " listed free but stays" : " moves but isn't listed"); }
        }
        check(disagree == 0, "free points match dragging: " + std::to_string(disagree) + " disagree " + first);
        check(loose > 0, "an unfixed sketch has free points: " + std::to_string(loose));
        // Fix the axis and every rectangle's corner: then nothing outside the radii's link is free.
        Sketch fixed = s;
        for (const SkPoint& p : s.points) if (!copies.count(p.id)) skAddConstraint(fixed, ConType::Fix, p.id, 0, p.x, p.y);
        SolveResult f = solveSketch(fixed);
        int freePoints = 0;
        for (int id : f.free) if (findPoint(fixed, id)) ++freePoints;
        check(f.ok && freePoints == 0, "with every point fixed, no point is free: " + std::to_string(freePoints));
        // A circle whose center is fixed but whose radius isn't: its id is listed.
        Sketch c; c.id = "c";
        const int ctr = skAddPoint(c, 1, 1), circle = skAddCircle(c, ctr, 2);
        skAddConstraint(c, ConType::Fix, ctr, 0, 1, 1);
        SolveResult cr = solveSketch(c);
        check(cr.ok && std::binary_search(cr.free.begin(), cr.free.end(), circle) && !std::binary_search(cr.free.begin(), cr.free.end(), ctr), "a fixed center with a free radius: the circle is free, its center isn't");
        skAddConstraint(c, ConType::Radius, circle, 0, 2);
        cr = solveSketch(c);
        check(cr.ok && cr.free.empty() && cr.dof == 0, "with its radius set, nothing is free");
    }
    { // Time: a big one, as the user's. Printed; the check is only that it solves.
        Sketch s = heavySketch(24);
        const auto t0 = std::chrono::steady_clock::now();
        SolveResult r = solveSketch(s);
        const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
        Sketch d = s;
        const SkPoint* p = findPoint(d, s.points[3].id);
        SkDrag drag{p->id, p->x + 0.3, p->y + 0.2};
        const auto t1 = std::chrono::steady_clock::now();
        SolveResult dr = solveSketch(d, &drag);
        const double dragMs = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t1).count();
        std::printf("  heavy sketch: %zu points, %zu curves, %zu constraints, dof %d: solve %.1f ms, a drag step %.1f ms\n",
                    s.points.size(), s.entities.size(), s.constraints.size(), r.dof, ms, dragMs);
        check(r.ok && dr.ok, "heavy sketch (24 rows) solves, and drags");
    }
}

static void sketchEditTests() {
    std::puts("[E] Sketch editing operations");
    Sketch s; s.id = "s";
    std::vector<int> r = skAddRectangle(s, 0, 0, 2, 1);
    check(r.size() == 4 && s.points.size() == 4 && s.constraints.size() == 4, "a rectangle is 4 lines with 4 constraints");
    SolveResult sr = solveSketch(s);
    check(sr.ok && sr.dof == 4, "a new rectangle can still move and resize, dof " + std::to_string(sr.dof));
    int d = skSmartDimension(s, {r[0]});
    const SkConstraint* c = nullptr;
    for (const auto& k : s.constraints) if (k.id == d) c = &k;
    check(c && c->type == ConType::Distance && std::abs(c->value - 2) < 1e-9, "a line's dimension is its current length");
    int d2 = skSmartDimension(s, {r[0], r[1]});
    for (const auto& k : s.constraints) if (k.id == d2) c = &k;
    check(c && c->type == ConType::Angle && std::abs(std::abs(c->value) - 90) < 1e-9, "two lines get an angle");
    size_t before = s.constraints.size();
    skAddConstraint(s, ConType::Horizontal, r[0]);
    check(s.constraints.size() == before, "the same constraint isn't added twice");
    int center = skAddPoint(s, 5, 5), circle = skAddCircle(s, center, 1.5);
    int d3 = skSmartDimension(s, {circle});
    for (const auto& k : s.constraints) if (k.id == d3) c = &k;
    check(c && c->type == ConType::Radius && c->diameter && std::abs(c->value - 3) < 1e-9, "a whole circle gets a diameter");
    {
        // Circles and arcs: diameter solves as twice the radius, and distances run from centers or rims.
        Sketch t; t.id = "t";
        const int o = skAddPoint(t, 0, 0), inner = skAddCircle(t, o, 1), outer = skAddArc(t, o, skAddPoint(t, 3, 0), skAddPoint(t, -3, 0));
        const int far = skAddCircle(t, skAddPoint(t, 10, 0), 2);
        auto find = [&](int id) -> SkConstraint* { for (SkConstraint& k : t.constraints) if (k.id == id) return &k; return nullptr; };
        const int dia = skSmartDimension(t, {inner});
        find(dia)->value = 4;
        check(solveSketch(t).ok && std::abs(findEntity(t, inner)->r - 2) < 1e-6, "a diameter of 4 makes a radius of 2");
        const int arcR = skSmartDimension(t, {outer});
        check(find(arcR) && !find(arcR)->diameter && std::abs(find(arcR)->value - 3) < 1e-9, "an arc gets a radius");
        const int gap = skSmartDimension(t, {inner, outer});
        SkConstraint* g1 = find(gap);
        check(g1 && g1->type == ConType::Distance && g1->arcCond == 1 && std::abs(g1->value - 1) < 1e-9, "a circle and an arc sharing a center: the gap between rims");
        const int between = skSmartDimension(t, {outer, far});
        SkConstraint* g2 = find(between);
        check(g2 && g2->arcCond == 0 && std::abs(g2->value - 10) < 1e-9, "two apart: between centers first");
        g2->arcCond = 1; g2->value = skMeasureDistance(t, *g2);
        check(std::abs(g2->value - 5) < 1e-9, "nearest rims: 10 - 3 - 2");
        g2->arcCond = 2; g2->value = skMeasureDistance(t, *g2);
        check(std::abs(g2->value - 15) < 1e-9, "farthest rims: 10 + 3 + 2");
        g2->arcCond = 1; g2->value = 7;
        SolveResult sr2 = solveSketch(t);
        check(sr2.ok && std::abs(skMeasureDistance(t, *find(between)) - 7) < 1e-5, "a gap of 7 between rims solves");
        check(std::abs(skMeasureDistance(t, *find(gap)) - 1) < 1e-5, "the gap between the shared-center rims holds");
        {
            // Picked by its rim against a point or a line: the nearest rim first, the others on request.
            Sketch u; u.id = "u";
            const int ring = skAddCircle(u, skAddPoint(u, 0, 0), 2), pt = skAddPoint(u, 5, 0);
            const int line = skAddLine(u, skAddPoint(u, -10, 6), skAddPoint(u, 10, 6));
            auto in = [&](int id) -> SkConstraint* { for (SkConstraint& k : u.constraints) if (k.id == id) return &k; return nullptr; };
            SkConstraint* toPoint = in(skSmartDimension(u, {ring, pt}));
            check(toPoint && toPoint->arcCond == 1 && std::abs(toPoint->value - 3) < 1e-9, "a rim and a point: 5 - 2");
            SkConstraint* toLine = in(skSmartDimension(u, {line, ring}));
            check(toLine && toLine->type == ConType::PointLineDistance && toLine->a == ring && toLine->arcCond == 1 && std::abs(toLine->value - 4) < 1e-9, "a rim and a line: 6 - 2");
            toLine->arcCond = 2;
            check(std::abs(skMeasureDistance(u, *toLine) - 8) < 1e-9, "the far rim to the line: 6 + 2");
            toLine->arcCond = 1; toLine->value = 1;
            const int lineId = toLine->id;
            check(solveSketch(u).ok && std::abs(skMeasureDistance(u, *in(lineId)) - 1) < 1e-6, "a rim 1 from the line solves");
        }
        Part p; p.sketches.push_back(t);
        Part back; std::string err;
        bool kept = parseProject(serializeProject(p), back, &err);
        for (const SkConstraint& k : kept ? back.sketches[0].constraints : std::vector<SkConstraint>{})
            if (k.id == between) kept = kept && k.arcCond == 1; else if (k.id == dia) kept = kept && k.diameter;
        check(kept, "rim distances and diameters survive saving: " + err);
    }
    skDeleteEntity(s, circle);
    check(!findPoint(s, center) && !findEntity(s, circle), "deleting a circle removes its unused center");
    bool stale = false;
    for (const auto& k : s.constraints) if (k.a == circle) stale = true;
    check(!stale, "deleting a curve removes its constraints");
    size_t points = s.points.size();
    skDeleteEntity(s, r[0]);
    check(s.points.size() == points, "a point other curves still use stays");
    int a = skAddPoint(s, 10, 0), b = skAddPoint(s, 11, 0), arc = skAddArc(s, a, b, skAddPoint(s, 10, 1));
    check(std::abs(findEntity(s, arc)->r - 1) < 1e-9, "an arc takes its radius from center to start");
    SolveResult sa = solveSketch(s);
    check(sa.ok, "an arc solves");
    int pid = findEntity(s, r[1])->p0;
    skDeletePoint(s, pid);
    check(!findEntity(s, r[1]), "deleting a point removes the curves using it");
    Part p;
    check(uniqueSketchId(p) == "sketch1", "first sketch id");
    p.sketches.push_back(s); p.sketches.back().id = "sketch1";
    check(uniqueSketchId(p) == "sketch2", "next sketch id");
    std::string f1 = uniqueFeatureId(p, "extrude");
    Feature e; e.id = f1; p.features.push_back(e);
    deleteFeature(p, f1);
    check(uniqueFeatureId(p, "extrude") != f1, "a deleted feature's id isn't reused");
}

static void cameraTests() {
    std::puts("[C] Camera orbit");
    const double k = 0.4 * 3.14159265358979323846 / 180;
    // The old camera's formula, kept here to show which direction it really moved the model.
    {
        const double d2r = 3.14159265358979323846 / 180;
        auto oldNearSideX = [&](double yaw) { // near point of a model at the origin, in the old view's right axis
            double y = 35 * d2r, startBack[3] = {std::sin(y), -std::cos(y), 0}; // looking level for clarity
            double ny = yaw * d2r, right[3] = {std::cos(ny), std::sin(ny), 0};
            return startBack[0] * right[0] + startBack[1] * right[1] + startBack[2] * right[2];
        };
        std::printf("  old camera, dragging right 10 px: near side moved %s\n", oldNearSideX(35 + 10 * 0.4) > 0 ? "right" : "left (inverted)");
    }
    auto nearPoint = [](const OrbitCamera& c, double out[3]) { for (int i = 0; i < 3; ++i) out[i] = c.target[i] + c.back[i]; };
    for (auto [yaw, pitch] : {std::pair<double, double>{35, 25}, {0, 0}, {120, -60}, {200, 80}}) {
        OrbitCamera c; c.setFromAngles(yaw, pitch);
        double p[3], v[3];
        nearPoint(c, p);
        OrbitCamera a = c; a.orbit(10, 0, k); a.toView(p, v);
        check(v[0] > 0.01 && std::abs(v[1]) < 1e-9, "dragging right moves the near side right");
        a = c; a.orbit(-10, 0, k); a.toView(p, v);
        check(v[0] < -0.01, "dragging left moves the near side left");
        a = c; a.orbit(0, -10, k); a.toView(p, v); // window y grows downward, so -10 is up
        check(v[1] > 0.01 && std::abs(v[0]) < 1e-9, "dragging up moves the near side up");
        a = c; a.orbit(0, 10, k); a.toView(p, v);
        check(v[1] < -0.01, "dragging down moves the near side down");
    }
    {
        // A free orbit keeps going over the top: a full turn upward comes back to the start with no lock.
        OrbitCamera c; c.setFromAngles(35, 25);
        OrbitCamera a = c;
        for (int i = 0; i < 900; ++i) a.orbit(0, -1, k);
        double err = 0;
        for (int i = 0; i < 3; ++i) err = std::max({err, std::abs(a.back[i] - c.back[i]), std::abs(a.up[i] - c.up[i]), std::abs(a.right[i] - c.right[i])});
        check(err < 1e-6, "a full vertical turn returns to the start, so there is no pole lock");
        a = c;
        for (int i = 0; i < 225; ++i) a.orbit(0, -1, k); // a quarter turn past level would stop a turntable
        for (int i = 0; i < 225; ++i) a.orbit(0, -1, k);
        check(a.up[2] * c.up[2] < 0, "the view can roll over upside down");
        // Long random drags must keep a valid rotation.
        std::mt19937 rng(5);
        std::uniform_real_distribution<double> d(-40, 40);
        for (int i = 0; i < 100000; ++i) a.orbit(d(rng), d(rng), k);
        double dotRU = a.right[0] * a.up[0] + a.right[1] * a.up[1] + a.right[2] * a.up[2];
        double lenB = std::sqrt(a.back[0] * a.back[0] + a.back[1] * a.back[1] + a.back[2] * a.back[2]);
        check(std::abs(dotRU) < 1e-9 && std::abs(lenB - 1) < 1e-9, "long drags keep the camera axes perpendicular");
    }
    {
        OrbitCamera c; c.setFromAngles(35, 25);
        double p[3] = {0, 0, 0}, v0[3], v1[3];
        c.toView(p, v0);
        c.pan(10, -10, 0.01); // right and up
        c.toView(p, v1);
        check(v1[0] > v0[0] && v1[1] > v0[1], "panning moves the model with the cursor");
    }
}

static void polyCount(const Out& o, const std::string& root, int& quads, int& tris) {
    quads = tris = 0;
    for (const Poly& p : o.m.polys) if (o.m.faces[p.face].root == root) (p.n == 4 ? quads : tris)++;
}
// Quads, n-gons (five corners or more) and true triangles on one face.
static void polyCount(const Out& o, const std::string& root, int& quads, int& ngons, int& tris) {
    quads = ngons = tris = 0;
    for (const Poly& p : o.m.polys) if (o.m.faces[p.face].root == root) (p.n == 4 ? quads : p.n == 3 ? tris : ngons)++;
}

static void quadTests() {
    std::puts("[Q] Quad topology");
    int q, t, ng;
    {
        Part p = stack(); Out o = make(p); healthy(o, "quad stack");
        polyCount(o, face(p, "cylinder1", "wall"), q, t);
        check(q == 24 && t == 0, "a 24-sided wall is 24 quads, got " + std::to_string(q) + " + " + std::to_string(t));
        polyCount(o, face(p, "cone1", "wall"), q, t);
        check(q == 0 && t == 24, "a cone to a tip is 24 triangles, got " + std::to_string(q) + " + " + std::to_string(t));
    }
    for (int n : {6, 12, 24, 48}) {
        // The case that started this: a narrower cone on a cylinder leaves a flat ring between two matching circles.
        StackOptions o; o.coneR1 = 0.3;
        Part p = stack(o); feat(p, "cylinder1")->sides = n; feat(p, "cone1")->sides = n;
        Out m = make(p); healthy(m, "ring " + std::to_string(n));
        polyCount(m, face(p, "cylinder1", "top"), q, ng, t);
        // A flat ring between two circles round one centre: each point joined to the one facing it, a ring of n quads, as
        // the user drew the Tripod's counterbore floors in their second reference. (Their first left holes with only a cut
        // across, and this check expected that: two n-gons round the hole.)
        check(q == n && ng == 0 && t == 0, "a flat ring between " + std::to_string(n) + "-sided circles is a ring of " + std::to_string(n) + " quads: got " +
              std::to_string(q) + " quads, " + std::to_string(ng) + " n-gons, " + std::to_string(t) + " triangles");
    }
    {
        StackOptions o; o.coneR1 = 0.3; o.coneR2 = 0.15;
        Part p = stack(o); feat(p, "cone1")->sides = 24;
        Out m = make(p); healthy(m, "frustum");
        polyCount(m, face(p, "cone1", "wall"), q, t);
        check(q == 24 && t == 0, "a cut cone wall is 24 quads, got " + std::to_string(q) + " + " + std::to_string(t));
    }
    {
        // A box with a 24-sided hole through it. The simple topology: the square top's corners reach in to the centred
        // hole along their diagonals (the shape's own symmetry), four n-gons; the sides, which nothing crosses, stay one
        // quad each. (The all-quad mode made rings of 24 and carried the hole's lines down the sides.)
        Part p; prim(p, "cube1", Shape::Block, Op::Base, 0, 0, 0, 2, 2, 2); prim(p, "hole1", Shape::Cylinder, Op::Cut, 0, 0, -1, 0.5, 4);
        Out o = make(p); healthy(o, "box with a hole");
        polyCount(o, face(p, "cube1", "top"), q, ng, t);
        check(t == 0 && q + ng == 4, "a box top round a hole is four n-gons, one per corner's diagonal, no triangle: got " + std::to_string(q) + " quads, " + std::to_string(ng) + " n-gons, " + std::to_string(t) + " triangles");
        polyCount(o, face(p, "cube1", "front"), q, ng, t);
        check(q == 1 && ng == 0 && t == 0, "the box's side is one quad: got " + std::to_string(q) + " + " + std::to_string(ng) + " + " + std::to_string(t));
        polyCount(o, face(p, "cube1", "bottom"), q, ng, t);
        check(t == 0 && q + ng == 4, "and the bottom the same: got " + std::to_string(q) + " quads, " + std::to_string(ng) + " n-gons, " + std::to_string(t) + " triangles");
    }
    {
        // Three holes in a row: each cut across so no polygon goes round it, n-gons between, no triangle on the plate.
        Part plate;
        prim(plate, "cube1", Shape::Block, Op::Base, 0, 0, 0, 10, 2, 1);
        prim(plate, "cylinder1", Shape::Cylinder, Op::Cut, -3, 0, -1, 0.5, 3);
        Feature row; row.id = "linear1"; row.kind = Kind::LinearPattern; row.op = Op::Union; row.a = 3; row.b = 3; row.axis = 0; row.patternTargets = {"cylinder1"};
        plate.features.push_back(row);
        Out o = make(plate); healthy(o, "plate with three holes");
        polyCount(o, face(plate, "cube1", "top"), q, ng, t);
        check(t == 0 && q + ng >= 4, "a plate with three holes in a row is cut into polygons round none of them, no triangle: " + std::to_string(q) + " quads, " + std::to_string(ng) + " n-gons, " + std::to_string(t) + " triangles");
    }
    {
        // A chamfer round a 24-sided hole has the hole's 24 columns: one ring of quads, no triangle.
        Part p; prim(p, "cube1", Shape::Block, Op::Base, 0, 0, 0, 2, 2, 2); prim(p, "hole1", Shape::Cylinder, Op::Cut, 0, 0, -1, 0.5, 4);
        Feature c; c.id = "chamfer1"; c.kind = Kind::Chamfer; c.radius = 0.1; c.edges = {{face(p, "hole1", "wall"), face(p, "cube1", "top")}};
        p.features.push_back(c);
        Out o = make(p); healthy(o, "chamfered hole");
        int cq = 0, ct = 0;
        for (const Poly& poly : o.m.polys) if (o.m.faces[poly.face].feature == "chamfer1") (poly.n == 4 ? cq : ct)++;
        check(cq > 0 && cq % 24 == 0 && ct == 0, "a chamfer round a 24-sided hole is rings of 24 quads, got " + std::to_string(cq) + " + " + std::to_string(ct));
    }
    {
        // A fillet all round a hole shares the hole's rim, so they take one count, as walls sharing a circle do: one set
        // by hand beats an automatic one, and of two set by hand the higher wins, with a warning.
        for (int holeSides : {0, 12}) {
            Part p; prim(p, "cube1", Shape::Block, Op::Base, 0, 0, 0, 2, 2, 2);
            Feature& hole = prim(p, "hole1", Shape::Cylinder, Op::Cut, 0, 0, -1, 0.5, 4);
            if (holeSides) { hole.sides = holeSides; hole.sidesExplicit = true; }
            Feature f = blend("fillet1", Kind::Fillet, 0.1, {{face(p, "hole1", "wall"), face(p, "cube1", "top")}});
            f.sides = 8; f.sidesExplicit = true;
            p.features.push_back(f);
            Out o = make(p); healthy(o, "fillet with its own count round a hole");
            const int want = holeSides ? holeSides : 8;
            int fq = 0, fo = 0;
            for (const Poly& poly : o.m.polys) if (o.m.faces[poly.face].feature == "fillet1") (poly.n == 4 ? fq : fo)++;
            polyCount(o, face(p, "hole1", "wall"), q, ng, t);
            const std::string setting = holeSides ? "a 12-sided hole" : "an automatic hole";
            check(q == want && ng == 0 && t == 0, "an 8-sided fillet round " + setting + ": the hole is " + std::to_string(want) + " quads, got " + std::to_string(q) + " + " + std::to_string(ng) + " + " + std::to_string(t));
            check(fq > 0 && fq % want == 0 && fo == 0, "and the fillet rings of " + std::to_string(want) + " quads, got " + std::to_string(fq) + " + " + std::to_string(fo));
            check(anyIssue(o, "the higher count wins") == (holeSides != 0), "two counts set by hand warn, an automatic one doesn't: " + issuesText(o));
        }
    }
    {
        // A tube's flat ends are rings between two circles round one centre: each outer point facing an inner one is
        // joined to it straight, so equal counts give a ring of quads (the user's Tripod reference), and 16 outside with 8
        // inside give 8 five-sided polygons. Before, each end was cut across into two n-gons round the hole.
        for (int inner : {16, 8}) {
            Part p;
            Feature& c = prim(p, "cylinder1", Shape::Cylinder, Op::Base, 0, 0, 0, 1, 1);
            c.sides = 16; c.sidesExplicit = true;
            Feature& h = prim(p, "hole1", Shape::Cylinder, Op::Cut, 0, 0, -1, 0.5, 3);
            h.sides = inner; h.sidesExplicit = true;
            Out o = make(p); healthy(o, "a tube");
            for (const std::string role : {"top", "bottom"}) {
                std::map<int, int> sizes;
                for (const Poly& poly : o.m.polys) if (o.m.faces[poly.face].root == face(p, "cylinder1", role)) sizes[poly.n]++;
                const std::map<int, int> want = inner == 16 ? std::map<int, int>{{4, 16}} : std::map<int, int>{{5, 8}};
                std::string got;
                for (const auto& [n, k] : sizes) got += " " + std::to_string(k) + "x" + std::to_string(n);
                check(sizes == want, "a tube's " + role + ", 16 sides round " + std::to_string(inner) + ", is " + (inner == 16 ? "16 quads" : "8 five-sided polygons") + ", got" + got);
            }
        }
    }
    {
        // A tube through another (a T both ways): each hole in the main tube is boxed, a ring of the branch's 24 lines
        // inside the box, rows round the main tube; the branch keeps its own clean columns. No triangle on either.
        Part p; prim(p, "cylinder1", Shape::Cylinder, Op::Base, 0, 0, 0, 0.6, 3); prim(p, "cross1", Shape::Cylinder, Op::Union, 0, 2, 1.5, 0.35, 4, 1, 90);
        Out o = make(p); healthy(o, "two tubes in a T");
        // Simple topology: the cells the other tube cuts are n-gons, never triangles; every column stays.
        int mq = 0, mt = 0, mn = 0, bq = 0, bt = 0, bn = 0;
        for (const Poly& poly : o.m.polys) {
            const FaceStat& f = o.m.faces[poly.face];
            if (f.surface != "cylinder") continue;
            if (f.feature == "cylinder1") (poly.n == 4 ? mq : poly.n == 3 ? mt : mn)++;
            else (poly.n == 4 ? bq : poly.n == 3 ? bt : bn)++;
        }
        check(mt == 0 && bt == 0 && mq > 0 && bq > 0, "two tubes in a T have no triangle: main " + std::to_string(mq) + " quads + " + std::to_string(mn) + " n-gons + " + std::to_string(mt) +
              ", branch " + std::to_string(bq) + " + " + std::to_string(bn) + " + " + std::to_string(bt));
        check(bq + bn == 48, "the branch keeps its 24 columns on each side of the main tube: " + std::to_string(bq + bn) + " polygons");
    }
    {
        // A triangular prism: its sides are quads, each end its own triangle, the shape's polygon. (The all-quad mode ran
        // a line down a side to give each end a fourth point.)
        Part p;
        Sketch s; s.id = "sketch1";
        s.points = {{1, 0, 0}, {2, 1, 0}, {3, 0, 1}};
        auto line = [](int e, int a, int b) { SkEntity l; l.id = e; l.p0 = a; l.p1 = b; return l; };
        s.entities = {line(11, 1, 2), line(12, 2, 3), line(13, 3, 1)};
        s.nextId = 100;
        p.sketches = {s};
        Feature e; e.id = "extrude1"; e.kind = Kind::Extrude; e.op = Op::Base; e.sketch = "sketch1"; e.c = 1;
        p.features = {e};
        Out o = make(p); healthy(o, "triangular prism");
        int pq = 0, pt = 0;
        for (const Poly& poly : o.m.polys) (poly.n == 4 ? pq : pt)++;
        check(pq == 3 && pt == 2, "a triangular prism is three quads and its two ends: " + std::to_string(pq) + " + " + std::to_string(pt));
    }
    {
        // Every polygon must cover exactly the triangles it came from.
        Part p = stack(); Out o = make(p);
        size_t covered = 0;
        for (const Poly& poly : o.m.polys) covered += poly.n - 2; // a polygon of n corners stands for n - 2 triangles
        check(covered == o.m.idx.size() / 3, "polygons cover every triangle exactly once");
    }
}

// Parts from files that once failed, and the reference parts' quad layouts and UVs. Shared out like fullSizeFillets.
static void partFileScenarios(int slice, int of) {
    auto mine = [&, next = 0]() mutable { return next++ % of == slice; };
    // Quad layout v4 on the user's two merged balls with a cone and a block: the cone's and the block's joins filleted,
    // then sharp. The ball between them has three holes, the block's a buried corner.
    for (const char* file : {"tests/refparts/25_balls_cone_block_filleted.anv", "tests/refparts/26_balls_cone_block_sharp.anv"}) {
        if (!mine()) continue;
        Part p; std::string err;
        check(loadProject(file, p, &err), std::string("balls, cone and block: loads: ") + err);
        const Build b = rebuild(p);
        LayoutReport r;
        const GameMesh m = featureLayoutMesh(p, b, r);
        bool quads = true; for (const Poly& q : m.polys) quads = quads && q.n == 4;
        check(b.ok && r.ok && r.openEdges == 0 && quads && m.polys.size() > 300, std::string("balls, cone and block: closed and all quads: ") + file + ": " + std::to_string(m.polys.size()) + " polys, " + r.why);
        layoutUvs(p, m, file, true);
    }
    // A size far too large is refused by the fillet's name, and the next size builds as ever.
    if (mine()) {
        Part p; std::string err;
        check(loadProject("tests/parts/fillet_crashes_kernel.anv", p, &err), "fillet crash: loads: " + err);
        RebuildCache cache;
        for (Feature& f : p.features) if (f.id == "fillet6") f.radius = 200;
        const Build bad = rebuild(p, &cache);
        check(!bad.ok && bad.error.rfind("fillet6:", 0) == 0, "fillet crash: refused by name: " + bad.error);
        for (Feature& f : p.features) if (f.id == "fillet6") f.radius = 5;
        const Build good = rebuild(p, &cache), fresh = rebuild(p);
        check(good.ok && fresh.ok && good.faces.size() == fresh.faces.size(), "fillet crash: a smaller size builds after it: " + good.error);
        std::atomic<bool> stop{true};
        LayoutReport r;
        featureLayoutMesh(p, good, r, &stop);
        check(!r.ok && r.why == "cancelled", "layout v4: gives up when its part has changed: " + r.why);
    }
    // Offset surface at 5, then back to 0, through one cache: the thicken on it comes back as in a fresh build.
    if (mine()) {
        Part p; std::string err;
        check(loadProject("tests/parts/thicken_offset_back_to_zero.anv", p, &err), "offset back to zero: loads: " + err);
        Feature* offset = nullptr;
        for (Feature& f : p.features) if (f.id == "offsetsurface1") offset = &f;
        if (offset) {
            RebuildCache cache;
            rebuild(p, &cache);
            offset->c = 5;
            rebuild(p, &cache);
            offset->c = 0;
            const Build cached = rebuild(p, &cache), fresh = rebuild(p);
            int inCached = 0, inFresh = 0;
            for (const FaceRec& r : cached.faces) inCached += r.feature == "thicken2";
            for (const FaceRec& r : fresh.faces) inFresh += r.feature == "thicken2";
            check(cached.ok == fresh.ok && inFresh > 0 && inCached == inFresh && cached.faces.size() == fresh.faces.size(),
                  "offset back to zero: the thicken comes back through the cache: " + std::to_string(inCached) + " faces, fresh " + std::to_string(inFresh) + " (" + cached.error + ")");
        }
    }
    // Offsetting faces that meet smoothly gives the same shape, to the byte, at every build. The kernel's joining
    // offset ordered it by memory address, so the thicken and the fillet on it meshed differently from run to run.
    if (mine()) {
        Part p; std::string err;
        check(loadProject("tests/parts/fillet_on_floating_thicken.anv", p, &err), "repeatable offset surface: loads: " + err);
        std::set<std::string> shapes;
        std::set<uint64_t> meshes;
        for (int i = 0; i < 6; ++i) {
            const Build b = rebuild(p);
            check(b.ok, "repeatable offset surface: builds: " + b.error);
            if (!b.ok) break;
            std::ostringstream text;
            BRepTools::Write(b.shape, text, false, false, TopTools_FormatVersion_CURRENT);
            shapes.insert(text.str());
            meshes.insert(meshHash(buildMesh(p, b)));
        }
        check(shapes.size() == 1 && meshes.size() == 1, "repeatable offset surface: 6 builds gave " + std::to_string(shapes.size()) + " shapes and " + std::to_string(meshes.size()) + " meshes");
    }
    // A conic fillet on a swept surface: which side of each edge the face lies on is decided in the face's
    // parameter plane. A 3D probe chose wrongly on the freeform side and left a non-manifold sliver at the end.
    if (mine()) {
        Part p; std::string err;
        check(loadProject("tests/parts/conic_fillet_on_swept_surface.anv", p, &err), "conic fillet on a swept surface: loads: " + err);
        // The part's own knitted body is inside out before any blend (the kernel-only original measures -0.0198 too),
        // so only what the blend touches is checked: it builds, stays watertight and manifold, and keeps the UVs right.
        const Out o = make(p);
        check(o.b.ok && o.m.ok, "conic fillet on a swept surface: builds and meshes: " + o.b.error);
        check(o.c.closed() && o.c.nonManifoldEdges == 0, "conic fillet on a swept surface: watertight and manifold: open " + std::to_string(o.c.openEdges) + ", nonmanifold " + std::to_string(o.c.nonManifoldEdges));
        check(o.c.uvOverlaps == 0 && o.c.islandOverlaps == 0 && o.c.maxDensityError < 0.08, "conic fillet on a swept surface: UVs");
    }
    // Fillets the kernel refuses as a whole: the edges it can build alone stay its own, the rest are hand-built, run
    // on past their ends and trimmed by the end faces (curved ones too), and fused into each body apart. Each adds a
    // small positive volume to the part without it, stays watertight and manifold, and loses no body.
    for (const auto& [file, fillet] : std::vector<std::pair<std::string, std::string>>{
             {"fillet_mirrored_corner_tangent_cap", "fillet1"}, {"fillet_two_edges_one_kernel_fails", "fillet1"}, {"fillet_on_floating_thicken", "fillet8"}}) {
        if (!mine()) continue;
        Part p; std::string err;
        check(loadProject("tests/parts/" + file + ".anv", p, &err), file + ": loads: " + err);
        Part without = p;
        for (size_t i = 0; i < without.features.size(); ++i)
            if (without.features[i].id == fillet) { without.features.resize(i); break; }
        const Out o = make(p), w = make(without);
        check(o.b.ok && o.m.ok, file + ": builds and meshes: " + o.b.error);
        check(o.c.closed() && o.c.nonManifoldEdges == 0, file + ": watertight and manifold: open " + std::to_string(o.c.openEdges) + ", nonmanifold " + std::to_string(o.c.nonManifoldEdges));
        auto solidVolume = [](const Build& b) { GProp_GProps g; BRepGProp::VolumeProperties(b.shape, g); return g.Mass(); };
        const double without_ = solidVolume(w.b), added = solidVolume(o.b) - without_;
        check(w.b.ok && added > 0 && added < 0.02 * without_, file + ": the fillet adds a little: " + std::to_string(added * 1e9) + " mm3 of " + std::to_string(without_ * 1e9));
    }
    // Two hollow corners of a pocket that the kernel refuses, each ending on a flat and a curved face (the contact
    // starts 0.15 mm before the flat one at the bottom; past the top face's corner at the top). Rebuilt in the faces
    // round them, no boolean: the part stays mirror-symmetric, its tolerances stay small (the fuse left 2.5 mm), and
    // each corner adds exactly the prism (1 - pi/4) r^2 h, since the curved floor and top are offsets of each other.
    // 70380.7576 mm3 once measured here came from gaps in the boolean result's wires; its mesh agreed with this one.
    if (mine()) {
        const std::string file = "fillet_pocket_corner_curved_caps";
        Part p; std::string err;
        check(loadProject("tests/parts/" + file + ".anv", p, &err), file + ": loads: " + err);
        const Out o = make(p);
        check(o.b.ok && o.m.ok, file + ": builds and meshes: " + o.b.error);
        check(o.c.closed() && o.c.nonManifoldEdges == 0 && o.c.flippedEdges == 0, file + ": watertight, manifold, none flipped");
        GProp_GProps g; BRepGProp::VolumeProperties(o.b.shape, g);
        check(std::abs(g.Mass() * 1e9 - 70379.9174) < 1e-3, file + ": volume " + std::to_string(g.Mass() * 1e9) + " mm3, expected 70379.9174");
        check(std::abs(g.CentreOfMass().X()) < 1e-9, file + ": both corners the same: centre x " + std::to_string(g.CentreOfMass().X()));
        double tol = 0;
        for (TopExp_Explorer v(o.b.shape, TopAbs_VERTEX); v.More(); v.Next()) tol = std::max(tol, BRep_Tool::Tolerance(TopoDS::Vertex(v.Current())));
        check(tol < 1e-5, file + ": largest vertex tolerance " + std::to_string(tol * 1e3) + " mm");
    }
    // The same part up to the exact width of the walls its fillet sits on, 14.5: the fillet then ends on their far edges
    // and the four walls are gone. The part mirrors, so its centre stays on x = 0. Any larger is refused, with the size
    // that does fit.
    if (mine()) {
        const std::string name = "fillet as large as its wall", in = "thicken2/offsetsurface1/splitline1/thicken3/extrude1/side/";
        const std::set<std::string> walls = {in + "e20/offset/s3/wall3", in + "e20/offset/s3/wall4", in + "e40/offset/s3/wall4", in + "e40/offset/s3/wall5"};
        Part p; std::string err;
        check(loadProject("tests/parts/fillet_pocket_corner_curved_caps.anv", p, &err), name + ": loads: " + err);
        Feature* fillet = nullptr;
        for (Feature& f : p.features) if (f.id == "fillet9") fillet = &f;
        check(fillet != nullptr, name + ": the part has fillet9");
        if (fillet) {
            double last = 0;
            for (const double radius : {13.5, 14.0, 14.4, 14.5}) {
                const std::string at = name + ", radius " + std::to_string(radius);
                fillet->radius = radius;
                const Out o = make(p);
                check(o.b.ok && o.m.ok, at + ": builds and meshes: " + o.b.error);
                if (!o.b.ok) continue;
                check(o.m.ok && o.c.closed() && o.c.nonManifoldEdges == 0 && o.c.flippedEdges == 0, at + ": watertight, manifold, none flipped: open " + std::to_string(o.c.openEdges) +
                      ", nonmanifold " + std::to_string(o.c.nonManifoldEdges) + ", flipped " + std::to_string(o.c.flippedEdges));
                double tol = 0;
                for (TopExp_Explorer v(o.b.shape, TopAbs_VERTEX); v.More(); v.Next()) tol = std::max(tol, BRep_Tool::Tolerance(TopoDS::Vertex(v.Current())));
                check(tol < 1e-5, at + ": largest vertex tolerance " + std::to_string(tol * 1e3) + " mm");
                GProp_GProps g; BRepGProp::VolumeProperties(o.b.shape, g);
                check(std::abs(g.CentreOfMass().X()) < 1e-7, at + ": mirrored: centre x " + std::to_string(g.CentreOfMass().X() * 1e3) + " mm");
                check(g.Mass() > last, at + ": more volume than the size before: " + std::to_string(g.Mass() * 1e9) + " mm3 after " + std::to_string(last * 1e9));
                last = g.Mass();
                std::set<std::string> left;
                for (const FaceRec& r : o.b.faces) if (walls.count(r.root)) left.insert(r.root);
                const size_t want = radius < 14.5 ? 4 : 0; // all four there until the last size, so "gone" means something
                check(left.size() == want, at + ": " + std::to_string(left.size()) + " of the four walls left, expected " + std::to_string(want));
            }
            fillet->radius = 14.501;
            const Build over = rebuild(p);
            check(!over.ok && over.error.find("The most that fits is 14.5") != std::string::npos, name + ": 14.501 is refused, saying what fits: " + (over.ok ? "it built" : over.error));
        }
    }
    // Its UVs on the reference parts: walls that go round, cones, balls, a torus, holes, blends.
    for (const auto& e : std::filesystem::directory_iterator("tests/refparts")) {
        if (!mine()) continue;
        Part p; std::string err;
        if (e.path().extension() != ".anv" || !loadProject(e.path().string(), p, &err)) continue;
        const Build b = rebuild(p);
        LayoutReport r;
        const GameMesh m = featureLayoutMesh(p, b, r);
        const std::string part = e.path().stem().string();
        // Blends that must always lay out: a ball corner between flat walls, a ring between two balls.
        if (part == "13_filleted_box_corner" || part == "23_two_balls" || part == "24_two_balls_odd_sides") check(r.ok && r.openEdges == 0, part + ": lays out closed: " + r.why);
        if (r.ok) layoutUvs(p, m, part, true);
    }
}
static void scenarios() {
    std::puts("[1] Block + cylinder + cone stack");
    {
        Part p = stack(); Out o = make(p); healthy(o, "stack");
        const std::string wall = face(p, "cylinder1", "wall"), coneWall = face(p, "cone1", "wall");
        check(hasRoot(o, face(p, "cube1", "top")) && hasRoot(o, wall) && hasRoot(o, coneWall), "stable names exist");
        check(!hasRoot(o, face(p, "cylinder1", "top")) && !hasRoot(o, face(p, "cylinder1", "bottom")) && !hasRoot(o, face(p, "cone1", "bottom")), "hidden caps are gone");
        check(rootTris(o, wall) == 48, "24-sided wall has 48 triangles, got " + std::to_string(rootTris(o, wall)));
        check(rootTris(o, coneWall) == 24, "24-sided cone has 24 triangles, got " + std::to_string(rootTris(o, coneWall)));
        check(o.m.islands.size() == 8, "6 block faces + 2 walls = 8 islands, got " + std::to_string(o.m.islands.size()));
        std::printf("  %zu verts, %zu tris, %zu islands, atlas %d px\n", o.m.verts.size(), o.m.idx.size() / 3, o.m.islands.size(), o.m.atlas);
    }
    std::puts("[2] Face count per shape");
    for (int n : {8, 12, 32, 64}) {
        Part p = stack(); feat(p, "cylinder1")->sides = n; feat(p, "cone1")->sides = n; Out o = make(p); healthy(o, "sides" + std::to_string(n));
        check(rootTris(o, face(p, "cylinder1", "wall")) == 2 * n, "wall follows " + std::to_string(n) + " sides");
    }
    std::puts("[3] Conflict on a shared circle: cone 16 vs cylinder 24");
    {
        Part p = stack(); auto* c = feat(p, "cone1"); c->sides = 16; c->sidesExplicit = true; auto* w = feat(p, "cylinder1"); w->sides = 24; w->sidesExplicit = true;
        Out o = make(p); healthy(o, "conflict");
        check(anyIssue(o, "higher count wins"), "conflict produces a warning");
        check(rootTris(o, face(p, "cone1", "wall")) == 24, "cone adopts 24 at the shared circle");
    }
    {
        // A blend used to divide a shared circle its own way, which put triangles on both faces beside it.
        auto conePart = [](int n) { Part p; Feature& c = prim(p, "cone1", Shape::Cone, Op::Base, 0, 0, 0, 1, 0.5, 2); c.sides = n; c.sidesExplicit = true; return p; };
        for (int n : {3, 4, 5, 6, 7, 12, 36, 48}) // 6 and under once looked like a partial edge, for having so few lines
            for (Kind k : {Kind::Chamfer, Kind::Fillet}) {
                const char* id = k == Kind::Chamfer ? "chamfer1" : "fillet1";
                Part p = conePart(n);
                const std::string wall = face(p, "cone1", "wall"), top = face(p, "cone1", "top");
                p.features.push_back(blend(id, k, 0.15, {{wall, top}}));
                Out o = make(p);
                if (n >= 12) healthy(o, "a blend on a cone"); // so few sides are far from round, which the density check rightly notes
                else check(o.b.ok && o.m.ok && o.c.closed(), "a blend on a low-sided cone builds and is closed");
                int q = 0, t = 0, bq = 0, bt = 0;
                polyCount(o, wall, q, t);
                polyCount(o, std::string(id) + "/" + edgeKey(wall, top), bq, bt);
                check(q == n && t == 0, "a cone wall keeps " + std::to_string(n) + " quads beside a blend, got " + std::to_string(q) + " + " + std::to_string(t));
                check(bt == 0 && bq % n == 0, "the blend follows the wall's " + std::to_string(n) + " columns, got " + std::to_string(bq) + " + " + std::to_string(bt));
            }
        Part both = conePart(36);
        const std::string wall = face(both, "cone1", "wall"), top = face(both, "cone1", "top"), bottom = face(both, "cone1", "bottom");
        both.features.push_back(blend("fillet1", Kind::Fillet, 0.12, {{wall, top}, {wall, bottom}}));
        Out o = make(both);
        healthy(o, "fillets on both rims of a cone");
        int q = 0, t = 0;
        polyCount(o, wall, q, t);
        check(q == 36 && t == 0, "blends on both rims leave the wall at 36 quads, got " + std::to_string(q) + " + " + std::to_string(t));
        for (int segments : {1, 3, 5}) { // the Segments setting multiplies the strips across, and the sides stay as they were
            Feature fillet = blend("fillet1", Kind::Fillet, 0.15, {{wall, top}});
            Feature chamfer = blend("chamfer1", Kind::Chamfer, 0.15, {{wall, top}});
            fillet.segments = chamfer.segments = segments;
            for (const Feature& b : {fillet, chamfer}) {
                Part p = conePart(6);
                p.features.push_back(b);
                Out s = make(p);
                check(s.b.ok && s.m.ok && s.c.closed(), b.id + " with segments builds and is closed");
                int bq = 0, bt = 0;
                polyCount(s, b.id + "/" + edgeKey(wall, top), bq, bt);
                check(bq == 6 * segments && bt == 0, b.id + " has 6 sides by " + std::to_string(segments) + " segments, got " + std::to_string(bq) + " + " + std::to_string(bt));
            }
        }
        for (int n : {3, 4, 6, 24}) {
            Part junction;
            Feature& cyl = prim(junction, "cylinder1", Shape::Cylinder, Op::Base, 0, 0, 0, 1, 2); cyl.sides = n; cyl.sidesExplicit = true;
            Feature& top2 = prim(junction, "cone1", Shape::Cone, Op::Union, 0, 0, 2, 1, 0.4, 1.5); top2.sides = n; top2.sidesExplicit = true;
            const std::string cylWall = face(junction, "cylinder1", "wall"), coneWall = face(junction, "cone1", "wall");
            junction.features.push_back(blend("fillet1", Kind::Fillet, 0.1, {{cylWall, coneWall}}));
            Out j = make(junction);
            check(j.b.ok && j.m.ok && j.c.closed(), "a freeform fillet builds and is closed at " + std::to_string(n) + " sides");
            polyCount(j, cylWall, q, t);
            check(q == n && t == 0, "a freeform fillet leaves the cylinder at " + std::to_string(n) + " quads, got " + std::to_string(q) + " + " + std::to_string(t));
            polyCount(j, coneWall, q, t);
            check(q == n && t == 0, "and the cone at " + std::to_string(n) + " quads, got " + std::to_string(q) + " + " + std::to_string(t));
        }
    }
    {
        // Two overlapping blocks, kept separate: both stay whole, unlike a merge, which counts the overlap once.
        Part separate;
        prim(separate, "cube1", Shape::Block, Op::Base, 0, 0, 0, 2, 2, 2);
        prim(separate, "cube2", Shape::Block, Op::NewBody, 1, 0, 0, 2, 2, 2);
        Out sep = make(separate);
        healthy(sep, "a separate body");
        check(std::abs(sep.c.volume - 16) < 1e-6, "two separate 8-unit blocks keep all 16 of their volume, got " + std::to_string(sep.c.volume));
        check(sep.m.faces.size() == 12, "separate blocks keep all 12 faces, got " + std::to_string(sep.m.faces.size()));
        std::string sepText = serializeProject(separate), sepErr;
        Part sepRead;
        check(parseProject(sepText, sepRead, &sepErr) && sepRead.features[1].op == Op::NewBody, "a separate body survives saving: " + sepErr);
        separate.features[1].op = Op::Union;
        Out merged = make(separate);
        check(std::abs(merged.c.volume - 12) < 1e-6, "merged, the same blocks share their overlap, got " + std::to_string(merged.c.volume));
        // A cut touching two separate bodies takes from both, or only from the one asked for.
        Part cutTwo;
        prim(cutTwo, "cube1", Shape::Block, Op::Base, 0, 0, 0, 2, 2, 2);
        prim(cutTwo, "cube2", Shape::Block, Op::NewBody, 2.5, 0, 0, 2, 2, 2);
        prim(cutTwo, "cube3", Shape::Block, Op::Cut, 1.25, 0, -1, 1.5, 4, 4);
        Out both = make(cutTwo);
        healthy(both, "a cut across two bodies");
        check(std::abs(both.c.volume - 12) < 1e-6, "a cut touching two bodies takes from both, volume " + std::to_string(both.c.volume) + " " + both.b.error);
        cutTwo.features[2].cutBodies = {"cube1"};
        Out onlyOne = make(cutTwo);
        healthy(onlyOne, "a cut limited to one body");
        check(std::abs(onlyOne.c.volume - 14) < 1e-6, "a cut limited to one body leaves the other whole, volume " + std::to_string(onlyOne.c.volume));
        std::string cutText = serializeProject(cutTwo), cutErr;
        Part cutRead;
        check(parseProject(cutText, cutRead, &cutErr) && cutRead.features[2].cutBodies.size() == 1, "the limit survives saving: " + cutErr);
        // A pattern around a sketch's line, which lies off-center, here along Z through x = 1.
        Part aroundLine;
        Sketch axisSketch;
        axisSketch.id = "sketch1";
        axisSketch.plane = 1; // XZ
        const int axisLine = skAddLine(axisSketch, skAddPoint(axisSketch, 1, 0), skAddPoint(axisSketch, 1, 1));
        aroundLine.sketches = {axisSketch};
        prim(aroundLine, "cube1", Shape::Block, Op::Base, 3, 0, 0, 1, 1, 1);
        Feature turned; turned.id = "circular1"; turned.kind = Kind::CircularPattern; turned.op = Op::Union; turned.a = 2; turned.b = 360;
        PlaneRef axisRef; axisRef.type = PlaneRef::Edge; axisRef.key = std::string(kSketchCurvePrefix) + "sketch1|" + std::to_string(axisLine);
        turned.planeRefs = {axisRef};
        aroundLine.features.push_back(turned);
        Out ringOut = make(aroundLine);
        healthy(ringOut, "a pattern around a sketch line");
        double lowest = 1e9;
        for (const Vert& v : ringOut.m.verts) lowest = std::min(lowest, v.p[0]);
        check(std::abs(ringOut.c.volume - 2) < 1e-6 && std::abs(lowest - (-1.5)) < 1e-6, "half a turn about x = 1 lands the copy at x = -1, lowest x " + std::to_string(lowest));
        // A cylinder's cap is straight strips: all quads with an even side count; with an odd one the strips end in one
        // five-sided polygon. (This expected a quad and a triangle there until the user's second Tripod reference, which
        // turns a hex pocket's five-sided wall from a quad and a triangle into one polygon; it's the same 3 triangles.)
        for (int n : {6, 7, 24, 25}) {
            Part capped;
            Feature& can = prim(capped, "cylinder1", Shape::Cylinder, Op::Base, 0, 0, 0, 1, 2); can.sides = n; can.sidesExplicit = true;
            Out capOut = make(capped);
            check(capOut.b.ok && capOut.m.ok && capOut.c.closed(), "a capped cylinder is closed at " + std::to_string(n) + " sides");
            int capQuads = 0, capNgons = 0, capTris = 0;
            polyCount(capOut, face(capped, "cylinder1", "top"), capQuads, capNgons, capTris);
            int pentagons = 0;
            for (const Poly& poly : capOut.m.polys) if (capOut.m.faces[poly.face].root == face(capped, "cylinder1", "top") && poly.n == 5) ++pentagons;
            const int wantQuads = n % 2 ? (n - 5) / 2 : (n - 2) / 2;
            check(capQuads == wantQuads && capTris == 0 && capNgons == n % 2 && pentagons == n % 2, "a " + std::to_string(n) + "-sided cap is " + std::to_string(wantQuads) + " quads + " + std::to_string(n % 2) +
                  " pentagons, no triangle, got " + std::to_string(capQuads) + " + " + std::to_string(capNgons) + " n-gons (" + std::to_string(pentagons) + " pentagons) + " + std::to_string(capTris));
        }
        std::puts("[3b] Sweep, loft, mirror and patterns");
        // A 1 by 2 profile, swept 3 along a straight path and lofted 2 to a copy above it.
        Part p;
        Sketch profile = rectSketch(1, 2);
        Sketch path;
        path.id = "sketch2";
        path.plane = 1; // XZ, so the path runs up, square to the profile
        skAddLine(path, skAddPoint(path, 0.5, 0), skAddPoint(path, 0.5, 3));
        p.sketches = {profile, path};
        Feature sweep; sweep.id = "sweep1"; sweep.kind = Kind::Sweep; sweep.op = Op::Base; sweep.sketch = "sketch1"; sweep.path = "sketch2";
        p.features = {sweep};
        Out s = make(p);
        healthy(s, "a straight sweep");
        check(std::abs(s.c.volume - 6) < 1e-3, "a swept 1 by 2 profile over 3 has volume 6, got " + std::to_string(s.c.volume));
        check(hasRoot(s, "sweep1/start") && hasRoot(s, "sweep1/end"), "a sweep has named ends");
        {
            // A sharp corner in the path, no radius: up 3, then across 3. Mitered as in SolidWorks, the profile centered
            // across the bend sweeps 2 x (3 + 3) = 12. Then the same with a 0.4 by 1 hole in the profile.
            for (int hole = 0; hole < 2; ++hole) {
                Part bent;
                Sketch prof = rectSketch(1, 2);
                if (hole) {
                    const int a = skAddPoint(prof, 0.3, 0.5), b = skAddPoint(prof, 0.7, 0.5), c = skAddPoint(prof, 0.7, 1.5), d = skAddPoint(prof, 0.3, 1.5);
                    skAddLine(prof, a, b); skAddLine(prof, b, c); skAddLine(prof, c, d); skAddLine(prof, d, a);
                }
                Sketch elbow;
                elbow.id = "sketch2";
                elbow.plane = 1;
                const int corner = skAddPoint(elbow, 0.5, 3);
                skAddLine(elbow, skAddPoint(elbow, 0.5, 0), corner);
                skAddLine(elbow, corner, skAddPoint(elbow, 3.5, 3));
                bent.sketches = {prof, elbow};
                bent.features = {sweep};
                Out o = make(bent);
                const std::string what = hole ? "a sweep with a hole round a sharp corner" : "a sweep round a sharp corner";
                healthy(o, what);
                const double want = hole ? 12 - 0.4 * 6 : 12;
                check(std::abs(o.c.volume - want) < 1e-3, what + " has volume " + std::to_string(want) + ", got " + std::to_string(o.c.volume));
                check(hasRoot(o, "sweep1/start") && hasRoot(o, "sweep1/end"), what + " has named ends");
                int unnamed = 0;
                for (const FaceRec& r : o.b.faces) unnamed += r.root.find("/face") != std::string::npos;
                check(unnamed == 0, what + ": every face named after its profile curve, " + std::to_string(unnamed) + " not");
            }
        }
        Part loftPart;
        Sketch upper = rectSketch(1, 2);
        upper.id = "sketch2";
        upper.offset = 2;
        loftPart.sketches = {profile, upper};
        Feature loft; loft.id = "loft1"; loft.kind = Kind::Loft; loft.op = Op::Base; loft.sections = {"sketch1", "sketch2"};
        loftPart.features = {loft};
        Out l = make(loftPart);
        healthy(l, "a loft");
        check(std::abs(l.c.volume - 4) < 1e-3, "a loft between matching profiles 2 apart has volume 4, got " + std::to_string(l.c.volume));
        std::string text = serializeProject(loftPart), err;
        Part reread;
        check(parseProject(text, reread, &err) && serializeProject(reread) == text, "a loft survives saving: " + err);
        {
            // Bodies instead of features: two separate blocks, 1 and 8 in volume; three copies of the big one only.
            Part two;
            prim(two, "cube1", Shape::Block, Op::Base, 0, 0, 0, 1, 1, 1);
            prim(two, "cube2", Shape::Block, Op::NewBody, 5, 0, 0, 2, 2, 2);
            Out first = make(two);
            std::string bigFace;
            for (const FaceRec& r : first.b.faces) if (r.feature == "cube2") { bigFace = r.root; break; }
            Feature row; row.id = "linear1"; row.kind = Kind::LinearPattern; row.op = Op::NewBody; row.a = 3; row.b = 4; row.axis = 1; row.patternBodies = {bigFace};
            two.features.push_back(row);
            Out o = make(two);
            check(o.b.ok && std::abs(o.c.volume - 25) < 1e-3, "a pattern of one body repeats only it: volume 25, got " + std::to_string(o.c.volume));
            int copies = 0;
            for (const FaceRec& r : o.b.faces) copies += r.root.rfind("linear1/", 0) == 0;
            check(copies == 12, "two copies of a six-sided body make 12 faces named as the pattern's, got " + std::to_string(copies));
            const std::string saved = serializeProject(two);
            Part back;
            check(parseProject(saved, back, &err) && back.features.back().patternBodies == row.patternBodies && serializeProject(back) == saved, "a pattern's bodies survive saving: " + err);
        }
        {
            // Boolean between bodies: two 2-cubes overlapping by half (8 each, 4 shared), and a unit cube apart that it
            // leaves alone. Combine 12, Subtract 4 (12 keeping the tool), Intersect 4, Exclude 8; plus the 1 apart.
            Part three;
            prim(three, "cube1", Shape::Block, Op::Base, 0, 0, 0, 2, 2, 2);
            prim(three, "cube2", Shape::Block, Op::NewBody, 1, 0, 0, 2, 2, 2);
            prim(three, "cube3", Shape::Block, Op::NewBody, 10, 0, 0, 1, 1, 1);
            Out before = make(three);
            auto faceOf = [&](const std::string& feature) { for (const FaceRec& r : before.b.faces) if (r.feature == feature) return r.root; return std::string(); };
            const struct { int op; bool keep; double volume; int bodies; const char* name; } cases[] = {
                {Feature::kBoolCombine, false, 13, 2, "combine"}, {Feature::kBoolSubtract, false, 5, 2, "subtract"}, {Feature::kBoolSubtract, true, 13, 3, "subtract keeping the tool"},
                {Feature::kBoolIntersect, false, 5, 2, "intersect"}, {Feature::kBoolExclude, false, 9, 3, "exclude"}};
            for (const auto& c : cases) {
                Part p = three;
                Feature bo; bo.id = "boolean1"; bo.kind = Kind::Boolean; bo.op = Op::NewBody; bo.boolOp = c.op; bo.keepTools = c.keep;
                bo.boolTargets = {faceOf("cube1")};
                bo.boolTools = {faceOf("cube2")};
                p.features.push_back(bo);
                Out o = make(p);
                int bodies = 0;
                for (TopExp_Explorer e(o.b.shape, TopAbs_SOLID); e.More(); e.Next()) ++bodies;
                check(o.b.ok && std::abs(o.c.volume - c.volume) < 1e-3 && bodies == c.bodies, std::string("boolean ") + c.name + ": volume " + std::to_string(c.volume) + " in " + std::to_string(c.bodies) +
                      " bodies, got " + std::to_string(o.c.volume) + " in " + std::to_string(bodies) + " " + o.b.error);
                const std::string saved = serializeProject(p);
                Part back;
                check(parseProject(saved, back, &err) && serializeProject(back) == saved && back.features.back().boolOp == c.op && back.features.back().keepTools == c.keep,
                      std::string("boolean ") + c.name + " survives saving: " + err);
            }
        }
        {
            // Delete Body: a 2-cube and a unit cube apart; the unit cube goes.
            Part p;
            prim(p, "cube1", Shape::Block, Op::Base, 0, 0, 0, 2, 2, 2);
            prim(p, "cube3", Shape::Block, Op::NewBody, 10, 0, 0, 1, 1, 1);
            Out before = make(p);
            auto rootsOf = [&](const Out& o, const std::string& feature) { std::vector<std::string> r; for (const FaceRec& x : o.b.faces) if (x.feature == feature) r.push_back(x.root); return r; };
            auto count = [](const TopoDS_Shape& s, TopAbs_ShapeEnum t) { int n = 0; for (TopExp_Explorer e(s, t); e.More(); e.Next()) ++n; return n; };
            Feature del; del.id = "deletebody1"; del.kind = Kind::DeleteBody; del.op = Op::NewBody; del.deleteRoots = {rootsOf(before, "cube3")[0]};
            p.features.push_back(del);
            Out o = make(p);
            check(o.b.ok && std::abs(o.c.volume - 8) < 1e-3 && count(o.b.shape, TopAbs_SOLID) == 1, "delete body: the unit cube goes, volume 8 in 1 body, got " + std::to_string(o.c.volume));
            std::string saved = serializeProject(p);
            Part back;
            check(parseProject(saved, back, &err) && serializeProject(back) == saved, "delete body survives saving: " + err);

            // Delete Face, open: the 2-cube's top goes, and the rest is a surface body of 5 faces.
            Part q;
            prim(q, "cube1", Shape::Block, Op::Base, 0, 0, 0, 2, 2, 2);
            Out cube = make(q);
            std::string top;
            double best = -1e9;
            for (const FaceRec& r : cube.b.faces) {
                GProp_GProps props;
                BRepGProp::SurfaceProperties(r.face, props);
                if (props.CentreOfMass().Z() > best) { best = props.CentreOfMass().Z(); top = r.root; }
            }
            Feature open; open.id = "deleteface1"; open.kind = Kind::DeleteFace; open.op = Op::NewBody; open.deleteRoots = {top};
            q.features.push_back(open);
            Out opened = make(q);
            check(opened.b.ok && count(opened.b.shape, TopAbs_SOLID) == 0 && count(opened.b.shape, TopAbs_SHELL) == 1 && count(opened.b.shape, TopAbs_FACE) == 5,
                  "delete face, open: no solid, one surface body of 5 faces, got " + std::to_string(count(opened.b.shape, TopAbs_SOLID)) + " solids, " + std::to_string(count(opened.b.shape, TopAbs_FACE)) + " faces " + opened.b.error);
            saved = serializeProject(q);
            check(parseProject(saved, back, &err) && serializeProject(back) == saved, "delete face survives saving: " + err);

            // Delete Face, patched: a unit boss on the 2-cube's top (9 in all) goes, faces and all: 8, still a solid.
            Part r;
            prim(r, "cube1", Shape::Block, Op::Base, 0, 0, 0, 2, 2, 2);
            prim(r, "cube2", Shape::Block, Op::Union, 0.5, 0.5, 2, 1, 1, 1);
            Out boss = make(r);
            check(std::abs(boss.c.volume - 9) < 1e-3, "delete face, patched: the boss makes 9, got " + std::to_string(boss.c.volume));
            Feature patch; patch.id = "deleteface1"; patch.kind = Kind::DeleteFace; patch.op = Op::NewBody; patch.deleteMode = Feature::kDeletePatch; patch.deleteRoots = rootsOf(boss, "cube2");
            r.features.push_back(patch);
            Out patched = make(r);
            check(patched.b.ok && std::abs(patched.c.volume - 8) < 1e-3 && count(patched.b.shape, TopAbs_SOLID) == 1,
                  "delete face, patched: the boss goes, volume 8 in a solid, got " + std::to_string(patched.c.volume) + " " + patched.b.error);
        }
        {
            // Split Line: a line across the 2-cube's middle (x = 0: test blocks are centered in x and y), on the XY plane,
            // both ways: the top, bottom, front and back are cut in two, 6 faces become 10, the solid stays one of volume 8,
            // and the 8 pieces have names of their own.
            Part p;
            prim(p, "cube1", Shape::Block, Op::Base, 0, 0, 0, 2, 2, 2);
            Sketch cut;
            cut.id = "splitsketch";
            cut.plane = 0;
            skAddLine(cut, skAddPoint(cut, 0, -2), skAddPoint(cut, 0, 2));
            p.sketches.push_back(cut);
            Feature sl; sl.id = "splitline1"; sl.kind = Kind::SplitLine; sl.op = Op::NewBody; sl.sketch = "splitsketch";
            p.features.push_back(sl);
            Out o = make(p);
            int faces = 0, solids = 0, pieces = 0;
            for (TopExp_Explorer e(o.b.shape, TopAbs_FACE); e.More(); e.Next()) ++faces;
            for (TopExp_Explorer e(o.b.shape, TopAbs_SOLID); e.More(); e.Next()) ++solids;
            for (const FaceRec& r : o.b.faces) pieces += r.root.rfind("splitline1/", 0) == 0;
            check(o.b.ok && faces == 10 && solids == 1 && pieces == 8 && std::abs(o.c.volume - 8) < 1e-3,
                  "split line across a cube: 10 faces, 1 solid, 8 named pieces, volume 8; got " + std::to_string(faces) + ", " + std::to_string(solids) + ", " + std::to_string(pieces) + ", " + std::to_string(o.c.volume) + " " + o.b.error);
            healthy(o, "a cube with a split line");
            p.features.back().splitWay = Feature::kSplitForward; // from z = 0 upward: still through the whole cube
            Out up = make(p);
            int upFaces = 0;
            for (TopExp_Explorer e(up.b.shape, TopAbs_FACE); e.More(); e.Next()) ++upFaces;
            check(up.b.ok && upFaces == 10, "split line one way, up through the cube: 10 faces, got " + std::to_string(upFaces));
            // Faces to split: only the top is cut, so 6 faces become 7; the front and back stay whole, each with a vertex
            // where the cut ends on its edge, and the skin stays closed.
            p.features.back().splitWay = Feature::kSplitBoth;
            p.features.back().splitFaces = {face(p, "cube1", "top")};
            Out some = make(p);
            int someFaces = 0, somePieces = 0;
            for (TopExp_Explorer e(some.b.shape, TopAbs_FACE); e.More(); e.Next()) ++someFaces;
            for (const FaceRec& r : some.b.faces) somePieces += r.root.rfind("splitline1/", 0) == 0;
            check(some.b.ok && someFaces == 7 && somePieces == 2 && std::abs(some.c.volume - 8) < 1e-3,
                  "split line on chosen faces: only the top cut, 7 faces, 2 pieces, volume 8; got " + std::to_string(someFaces) + ", " + std::to_string(somePieces) + ", " + std::to_string(some.c.volume) + " " + some.b.error);
            healthy(some, "a cube with only its top split");
            p.features.back().splitFaces = {face(p, "cube1", "top"), face(p, "cube1", "front")};
            Out two = make(p);
            int twoFaces = 0;
            for (TopExp_Explorer e(two.b.shape, TopAbs_FACE); e.More(); e.Next()) ++twoFaces;
            check(two.b.ok && twoFaces == 8, "split line on the top and front: 8 faces, got " + std::to_string(twoFaces));
            healthy(two, "a cube with its top and front split");
            p.features.back().splitFaces = {"nothing/here"};
            check(anyIssue(make(p), "isn't on a body"), "split line: a chosen face that's gone is flagged");
            p.features.back().splitWay = Feature::kSplitForward;
            p.features.back().splitFaces = {face(p, "cube1", "top")};
            const std::string saved = serializeProject(p);
            Part back;
            check(parseProject(saved, back, &err) && serializeProject(back) == saved && back.features.back().splitWay == Feature::kSplitForward && back.features.back().splitFaces.size() == 1,
                  "split line survives saving: " + err);
        }
        {
            const double kPi = 3.14159265358979323846;
            // Project Curve. The curve's length, in part units, over all its wires, and how many wires.
            auto curveOf = [](const Out& o, const std::string& id, int& wires) {
                double length = 0;
                wires = 0;
                for (const Build::Curve& c : o.b.curves) {
                    if (c.id != id) continue;
                    for (TopExp_Explorer w(c.wires, TopAbs_WIRE); w.More(); w.Next()) ++wires;
                    for (TopExp_Explorer e(c.wires, TopAbs_EDGE); e.More(); e.Next()) { BRepAdaptor_Curve a(TopoDS::Edge(e.Current())); length += GCPnts_AbscissaPoint::Length(a); }
                }
                return length / o.b.resolved.scale;
            };
            // Sketch on faces: the line x = 0 across the 2-cube (centered in x and y, z from 0 to 2), on the XY plane.
            // Up onto the top face alone: 2 long. Both ways onto every face: right round the cube, 8 long, one closed wire.
            Part p;
            prim(p, "cube1", Shape::Block, Op::Base, 0, 0, 0, 2, 2, 2);
            Sketch line;
            line.id = "projsketch";
            line.plane = 0;
            skAddLine(line, skAddPoint(line, 0, -2), skAddPoint(line, 0, 2));
            p.sketches.push_back(line);
            Feature pc; pc.id = "curve1"; pc.kind = Kind::ProjectCurve; pc.op = Op::NewBody; pc.sketch = "projsketch"; pc.splitWay = Feature::kSplitForward;
            pc.projectFaces = {shapeFace(p, "cube1", "top")};
            p.features.push_back(pc);
            Out top = make(p);
            int wires = 0;
            const double topLength = curveOf(top, "curve1", wires);
            check(top.b.ok && std::abs(topLength - 2) < 1e-4 && wires == 1 && std::abs(top.c.volume - 8) < 1e-3,
                  "project curve onto the cube's top: 2 long in 1 wire, the cube untouched; got " + std::to_string(topLength) + ", " + std::to_string(wires) + " " + top.b.error);
            p.features.back().projectFaces.clear();
            p.features.back().splitWay = Feature::kSplitBoth;
            Out round = make(p);
            const double roundLength = curveOf(round, "curve1", wires);
            check(round.b.ok && std::abs(roundLength - 8) < 1e-4 && wires == 1, "project curve both ways onto every face: 8 long in 1 wire; got " + std::to_string(roundLength) + ", " + std::to_string(wires));
            const std::string saved = serializeProject(p);
            Part back;
            check(parseProject(saved, back, &err) && serializeProject(back) == saved && back.features.back().kind == Kind::ProjectCurve, "project curve survives saving: " + err);

            // Sketch on sketch: a unit circle on XY (a cylinder up Z, seen along Z) meets a level line at z = 1 on XZ (a
            // plane, seen along Y): the unit circle at z = 1, 2 pi long. Then a 0.1 circle on XZ at (1, 1) sweeps along it.
            Part q;
            Sketch ring; ring.id = "ring"; ring.plane = 0;
            skAddCircle(ring, skAddPoint(ring, 0, 0), 1);
            Sketch level; level.id = "level"; level.plane = 1;
            skAddLine(level, skAddPoint(level, -3, 1), skAddPoint(level, 3, 1));
            Sketch dot; dot.id = "dot"; dot.plane = 1;
            skAddCircle(dot, skAddPoint(dot, 1, 1), 0.1);
            q.sketches = {ring, level, dot};
            Feature meet; meet.id = "curve1"; meet.kind = Kind::ProjectCurve; meet.op = Op::NewBody; meet.sketch = "ring"; meet.projectOnto = "level";
            q.features.push_back(meet);
            Out met = make(q);
            const double metLength = curveOf(met, "curve1", wires);
            check(met.b.ok && std::abs(metLength - 2 * kPi) < 1e-3 && wires == 1, "project curve, sketch on sketch: a 2 pi circle in 1 wire; got " + std::to_string(metLength) + ", " + std::to_string(wires) + " " + met.b.error);
            Feature sw; sw.id = "sweep1"; sw.kind = Kind::Sweep; sw.op = Op::Base; sw.sketch = "dot"; sw.path = "curve1";
            q.features.push_back(sw);
            Out swept = make(q);
            const double ring3 = 2 * kPi * 1 * kPi * 0.01; // Pappus: the circle's area round a 1 radius
            // Measured on the solid itself: the game mesh's volume is less, its 24 sides a turn cutting both circles' bulge.
            GProp_GProps solidProps;
            if (swept.b.ok) BRepGProp::VolumeProperties(swept.b.shape, solidProps);
            const double sweptVolume = swept.b.ok ? solidProps.Mass() / std::pow(swept.b.resolved.scale, 3) : 0;
            check(swept.b.ok && std::abs(sweptVolume - ring3) < 1e-4, "sweep along a projected curve: a ring of " + std::to_string(ring3) + ", got " + std::to_string(sweptVolume) + " " + swept.b.error);
        }
        {
            const double kPi = 3.14159265358979323846;
            // Planar Surface from a sketch: a 2 square with a 0.5 hole fills 4 - pi/4 in one face named planar1/face1, and
            // the part's volume is still zero (a surface body). From the 2-cube's four top edges: the 4 top, a new body.
            auto areaOf = [](const Out& o, const std::string& prefix, int& count) {
                double area = 0;
                count = 0;
                for (const FaceRec& r : o.b.faces) {
                    if (r.root.rfind(prefix, 0) != 0) continue;
                    ++count;
                    GProp_GProps g;
                    BRepGProp::SurfaceProperties(r.face, g);
                    area += g.Mass();
                }
                return area / (o.b.resolved.scale * o.b.resolved.scale);
            };
            Part p;
            Sketch sq; sq.id = "square"; sq.plane = 0;
            const int a = skAddPoint(sq, -1, -1), b = skAddPoint(sq, 1, -1), c = skAddPoint(sq, 1, 1), d = skAddPoint(sq, -1, 1);
            skAddLine(sq, a, b); skAddLine(sq, b, c); skAddLine(sq, c, d); skAddLine(sq, d, a);
            skAddCircle(sq, skAddPoint(sq, 0, 0), 0.5);
            p.sketches.push_back(sq);
            Feature ps; ps.id = "planar1"; ps.kind = Kind::PlanarSurface; ps.op = Op::NewBody; ps.sketch = "square";
            p.features.push_back(ps);
            Out o = make(p);
            int count = 0;
            const double area = areaOf(o, "planar1/", count);
            check(o.b.ok && count == 1 && std::abs(area - (4 - kPi / 4)) < 1e-4, "planar surface from a sketch with a hole: one face of 4 - pi/4, got " + std::to_string(count) + " of " + std::to_string(area) + " " + o.b.error);
            const std::string saved = serializeProject(p);
            Part back;
            check(parseProject(saved, back, &err) && serializeProject(back) == saved && back.features.back().kind == Kind::PlanarSurface, "planar surface survives saving: " + err);

            Part e;
            prim(e, "cube1", Shape::Block, Op::Base, 0, 0, 0, 2, 2, 2);
            const std::string topRoot = shapeFace(e, "cube1", "top");
            Feature pe; pe.id = "planar1"; pe.kind = Kind::PlanarSurface; pe.op = Op::NewBody;
            for (const char* side : {"front", "right", "back", "left"}) { PlaneRef r; r.type = PlaneRef::Edge; r.key = edgeKey(topRoot, shapeFace(e, "cube1", side)); pe.planeRefs.push_back(r); }
            e.features.push_back(pe);
            Out lid = make(e);
            const double lidArea = areaOf(lid, "planar1/", count);
            check(lid.b.ok && count == 1 && std::abs(lidArea - 4) < 1e-4, "planar surface from the cube's top edges: one face of 4, got " + std::to_string(count) + " of " + std::to_string(lidArea) + " " + lid.b.error);
            // Edges that don't close a loop are refused with a reason, not a wrong face.
            e.features.back().planeRefs.pop_back();
            Out open = make(e);
            check(!open.b.ok && open.b.error.find("close") != std::string::npos, "planar surface from an open chain of edges says they don't close: " + open.b.error);
        }
        {
            // Shell: the 2-cube open at the top with 0.2 walls keeps 8 - 1.6 x 1.6 x 1.8 = 3.392 in one solid of 11 faces
            // (5 outside, 5 inside, the rim). With no face it's hollowed closed: 8 - 1.6^3 = 3.904, 12 faces.
            Part p;
            prim(p, "cube1", Shape::Block, Op::Base, 0, 0, 0, 2, 2, 2);
            const std::string top = shapeFace(p, "cube1", "top");
            Feature sh; sh.id = "shell1"; sh.kind = Kind::Shell; sh.op = Op::NewBody; sh.thickness = 0.2; sh.shellFaces = {top};
            p.features.push_back(sh);
            Out o = make(p);
            int faces = 0, solids = 0;
            for (TopExp_Explorer e(o.b.shape, TopAbs_FACE); e.More(); e.Next()) ++faces;
            for (TopExp_Explorer e(o.b.shape, TopAbs_SOLID); e.More(); e.Next()) ++solids;
            check(!top.empty() && o.b.ok && std::abs(o.c.volume - 3.392) < 1e-3 && faces == 11 && solids == 1,
                  "shell open at the top: volume 3.392 and 11 faces, got " + std::to_string(o.c.volume) + ", " + std::to_string(faces) + " " + o.b.error);
            healthy(o, "a shelled cube");
            p.features.back().shellFaces.clear();
            Out closed = make(p);
            check(closed.b.ok && std::abs(closed.c.volume - 3.904) < 1e-3, "shell with no face: hollow and closed, volume 3.904, got " + std::to_string(closed.c.volume) + " " + closed.b.error);
            p.features.back().shellFaces = {top};
            const std::string saved = serializeProject(p);
            Part back;
            check(parseProject(saved, back, &err) && serializeProject(back) == saved && back.features.back().shellFaces == std::vector<std::string>{top} && back.features.back().thickness == 0.2,
                  "shell survives saving: " + err);
            // Suppress: the shell left out, the cube whole again, and the flag kept in the file.
            p.features.back().suppressed = true;
            Out whole = make(p);
            check(whole.b.ok && std::abs(whole.c.volume - 8) < 1e-3, "a suppressed shell leaves the cube whole, got " + std::to_string(whole.c.volume));
            Part again;
            check(parseProject(serializeProject(p), again, &err) && again.features.back().suppressed, "suppressed survives saving: " + err);
            // Configurations: each keeps its own variables and suppressed features; globals are everyone's.
            Part q = p;
            q.features.back().suppressed = false;
            q.variables = {{"t", "0.2"}, {"g", "5"}};
            q.features.back().exprs["thickness"] = "t";
            check(addConfiguration(q, "Thin") == "Thin" && q.configs.size() == 2 && q.configs[0].name == "Default" && q.activeConfig == "Thin", "a first configuration names the old state Default");
            check(q.variables.size() == 2 && q.variables[0].config.empty() && q.variables[1].config.empty(), "the first configuration leaves the variables global");
            // t becomes each configuration's own: Thin's live, Default's kept.
            q.variables[0].config = "Thin";
            q.variables[0].expr = "0.1";
            q.configs[0].vars = {{"t", "0.2", "Default"}};
            Out thin = make(q);
            check(thin.b.ok && std::abs(thin.c.volume - 1.844) < 1e-3, "configuration Thin: walls 0.1, volume 1.844, got " + std::to_string(thin.c.volume) + " " + thin.b.error);
            addConfiguration(q, "Solid");
            q.features.back().suppressed = true;
            Out solid = make(q);
            check(solid.b.ok && std::abs(solid.c.volume - 8) < 1e-3, "configuration Solid: shell suppressed, got " + std::to_string(solid.c.volume));
            check(q.variables.size() == 2 && q.variables[1].name == "t" && q.variables[1].config == "Solid" && q.variables[1].expr == "0.1", "a new configuration copies the active one's own variables");
            check(switchConfiguration(q, "Default") && q.variables.size() == 2 && q.variables[1].name == "t" && q.variables[1].expr == "0.2" && !q.features.back().suppressed, "back to Default: its own variables again");
            check(q.variables[0].name == "g" && q.variables[0].config.empty() && q.variables[0].expr == "5", "a global stays, once, through switches");
            Out def = make(q);
            check(def.b.ok && std::abs(def.c.volume - 3.392) < 1e-3, "configuration Default: volume 3.392, got " + std::to_string(def.c.volume));
            const std::string configsSaved = serializeProject(q);
            Part cb;
            check(parseProject(configsSaved, cb, &err) && serializeProject(cb) == configsSaved && cb.activeConfig == "Default", "configurations survive saving: " + err);
            check(switchConfiguration(cb, "Solid") && cb.features.back().suppressed && switchConfiguration(cb, "Thin") && !cb.features.back().suppressed && cb.variables.size() == 2 && cb.variables[1].expr == "0.1",
                  "configurations read back switch to their own variables");
            check(!switchConfiguration(cb, "Nope"), "an unknown configuration is refused");
            // Names: a global's is no configuration's; configurations may share one.
            check(!variableNameFree(cb, "g", "Thin") && !variableNameFree(cb, "t", "") && variableNameFree(cb, "u", "Thin") && !variableNameFree(cb, "t", "Default"),
                  "variable names: globals unique everywhere, a configuration's unique in it");
            // A variable only one configuration has exists only while it's active.
            cb.variables.push_back({"onlythin", "2", "Thin"});
            check(switchConfiguration(cb, "Default") && std::none_of(cb.variables.begin(), cb.variables.end(), [](const Variable& v) { return v.name == "onlythin"; }) &&
                      switchConfiguration(cb, "Thin") && std::any_of(cb.variables.begin(), cb.variables.end(), [](const Variable& v) { return v.name == "onlythin"; }),
                  "a configuration's variable exists only in it");
            // Renaming a configuration's variable renames it in every configuration and in what uses it.
            std::string renameErr;
            check(renameVariable(cb, "t", "wall", &renameErr) && cb.features.back().exprs["thickness"] == "wall" &&
                      std::all_of(cb.configs.begin(), cb.configs.end(), [](const Configuration& c) { return std::none_of(c.vars.begin(), c.vars.end(), [](const Variable& v) { return v.name == "t"; }); }),
                  "renaming a configuration's variable renames it everywhere: " + renameErr);
            // Renaming a configuration moves its variables with it.
            check(renameConfiguration(cb, "Thin", "Slim") && cb.activeConfig == "Slim" && std::all_of(cb.variables.begin(), cb.variables.end(), [](const Variable& v) { return v.config.empty() || v.config == "Slim"; }),
                  "a renamed configuration keeps its variables");
            // Groups, comments, a configuration's group name and color groups survive saving.
            cb.variables[0].group = "Sizes";
            cb.variables[0].comment = "the diameter";
            addVariableGroup(cb, "global", "Sizes");
            addVariableGroup(cb, "colors", "Paint");
            cb.colorVars.push_back({"Red", 0xFF0000FFu, "Paint", "for the body"});
            cb.configs[0].label = "Base sizes";
            const std::string grouped = serializeProject(cb);
            Part gb;
            check(parseProject(grouped, gb, &err) && serializeProject(gb) == grouped && gb.variables[0].group == "Sizes" && gb.variables[0].comment == "the diameter" &&
                      gb.varGroups.size() == 2 && gb.colorVars.back().group == "Paint" && gb.configs[0].label == "Base sizes",
                  "variable groups and comments survive saving: " + err);
            // Down to one configuration: its variables become global.
            check(deleteConfiguration(gb, "Solid") && deleteConfiguration(gb, "Slim") && gb.configs.empty() && gb.activeConfig.empty() &&
                      std::all_of(gb.variables.begin(), gb.variables.end(), [](const Variable& v) { return v.config.empty(); }),
                  "the last configuration left gives its variables to the part");
            // Older files gave every configuration its own value of every variable: one that differs becomes each
            // configuration's own, the others global, and each configuration computes what it did.
            Part old;
            check(parseProject("ANVIL\t2\nvariable\tt\t0.2\nvariable\tk\t3\nconfig\tDefault\t1\nconfig\tThin\t0\nconfigvar\tt\t0.1\nconfigvar\tk\t3\n", old, &err), "an older configured part reads: " + err);
            check(old.variables.size() == 2 && old.variables[0].config == "Default" && old.variables[1].config.empty() && old.configs[1].vars.size() == 1 &&
                      old.configs[1].vars[0].name == "t" && old.configs[1].vars[0].expr == "0.1",
                  "older configuration values: t becomes each configuration's, k stays global");
            check(switchConfiguration(old, "Thin") && old.variables.size() == 2 && old.variables[0].name == "k" && old.variables[1].name == "t" && old.variables[1].expr == "0.1",
                  "the older part's Thin still has its own t");
        }
        {
            // Assemblies: a block with a hole and a pin, in files of their own, put together by mates.
            const std::filesystem::path dir = std::filesystem::temp_directory_path() / "anvil_asm_test";
            std::filesystem::create_directories(dir);
            Part base;
            prim(base, "base", Shape::Block, Op::Base, 0, 0, 0, 2, 2, 2);
            prim(base, "hole", Shape::Cylinder, Op::Cut, 0, 0, 0, 0.25, 2);
            Part pin;
            prim(pin, "pin", Shape::Cylinder, Op::Base, 0, 0, 0, 0.25, 1);
            std::string err;
            check(saveProject(base, (dir / "asm_base.anv").string(), &err) && saveProject(pin, (dir / "asm_pin.anv").string(), &err), "assembly parts saved: " + err);
            Part a;
            a.assembly = true;
            a.folder = dir.string();
            Feature c1; c1.id = "comp1"; c1.kind = Kind::Component; c1.op = Op::NewBody; c1.file = "asm_base.anv"; c1.fixed = true; c1.x = c1.y = c1.z = 0; c1.a = c1.b = c1.c = 0;
            Feature c2 = c1; c2.id = "comp2"; c2.file = "asm_pin.anv"; c2.fixed = false; c2.x = 5; c2.y = 3; c2.z = 1; c2.a = 90;
            a.features = {c1, c2};
            auto boxOf = [](const Build& b, const std::string& comp, double lo[3], double hi[3]) {
                Bnd_Box box;
                for (const FaceRec& r : b.faces) if (r.feature == comp) BRepBndLib::Add(r.face, box);
                if (box.IsVoid()) { for (int k = 0; k < 3; ++k) lo[k] = hi[k] = 1e9; return; }
                box.SetGap(0);
                box.Get(lo[0], lo[1], lo[2], hi[0], hi[1], hi[2]);
            };
            auto near = [](double v, double want) { return std::abs(v - want) < 2e-3; }; // the box is the tessellation's, a little loose on curves
            double lo[3], hi[3];
            Build placedOnly = rebuild(a);
            boxOf(placedOnly, "comp2", lo, hi);
            check(placedOnly.ok && near((lo[0] + hi[0]) / 2, 5) && near((lo[1] + hi[1]) / 2, 2.5) && near((lo[2] + hi[2]) / 2, 1),
                  "a component goes where its placement puts it, turned 90 degrees about X: " + placedOnly.error + " at " + std::to_string((lo[0] + hi[0]) / 2) + " " + std::to_string((lo[1] + hi[1]) / 2) + " " + std::to_string((lo[2] + hi[2]) / 2));
            const std::string pinWall = "comp2/" + face(pin, "pin", "wall"), pinBottom = "comp2/" + face(pin, "pin", "bottom");
            const std::string holeWall = "comp1/" + face(base, "hole", "wall"), baseTop = "comp1/" + face(base, "base", "top");
            Feature m1; m1.id = "mate1"; m1.kind = Kind::Mate; m1.mateType = Feature::kMateConcentric; m1.mateFaces = {holeWall, pinWall}; m1.c = 0;
            Feature m2 = m1; m2.id = "mate2"; m2.mateType = Feature::kMateCoincident; m2.mateFaces = {baseTop, pinBottom};
            a.features.push_back(m1);
            a.features.push_back(m2);
            Build mated = rebuild(a);
            boxOf(mated, "comp2", lo, hi);
            bool clean = true;
            for (const Issue& i : mated.issues) if (i.msg.find("mate") != std::string::npos) clean = false;
            check(mated.ok && clean && near(lo[0], -0.25) && near(hi[0], 0.25) && near(lo[1], -0.25) && near(hi[1], 0.25) && near(lo[2], 2) && near(hi[2], 3),
                  "concentric and coincident mates put the pin in the hole, standing on the top: " + mated.error + " z " + std::to_string(lo[2]) + ".." + std::to_string(hi[2]) +
                  " x " + std::to_string(lo[0]) + ".." + std::to_string(hi[0]));
            bool named = false;
            for (const FaceRec& r : mated.faces) named = named || r.root == pinWall;
            check(named && mated.componentMaterials.count(pinWall), "component faces are named <component>/<root>, with their part's material");
            Out asmMesh = make(a);
            check(asmMesh.m.ok && !asmMesh.m.faces.empty(), "an assembly makes a game mesh");
            // The components' bottom faces once faced inward. (Not healthy(): the pin stands on the hole's rim, its circle.)
            check(asmMesh.c.flippedEdges == 0 && asmMesh.c.openEdges == 0 && std::abs(asmMesh.c.volume - 7.804) < 0.01,
                  "an assembly's faces all face outward: " + std::to_string(asmMesh.c.flippedEdges) + " flipped, volume " + std::to_string(asmMesh.c.volume));
            {
                Part holder;
                holder.folder = dir.string();
                Feature in; in.id = "insert1"; in.kind = Kind::InsertPart; in.op = Op::NewBody; in.file = "asm_base.anv";
                holder.features = {in};
                healthy(make(holder), "an inserted part's game mesh");
            }
            a.features.back().mateType = Feature::kMateDistance;
            a.features.back().c = 0.5;
            Build apart = rebuild(a);
            boxOf(apart, "comp2", lo, hi);
            check(apart.ok && near(lo[2], 2.5) && near(hi[2], 3.5), "a distance mate holds the pin 0.5 above the top, got z " + std::to_string(lo[2]));
            Part ab;
            const std::string asmText = serializeProject(a);
            check(parseProject(asmText, ab, &err) && serializeProject(ab) == asmText && ab.assembly && ab.features[1].file == "asm_pin.anv" && ab.features[3].mateFaces == a.features[3].mateFaces &&
                  ab.features[3].mateType == Feature::kMateDistance && ab.features[0].fixed, "an assembly survives saving: " + err);
            a.features.back().mateType = Feature::kMateCoincident;
            a.features.back().c = 0;
            check(saveProject(a, (dir / "asm.xass").string(), &err), "assembly saved: " + err);
            // The pin edited in the assembly: the block is there as a reference, in the pin's own frame, where its top is
            // the pin's bottom (z = 0).
            Part inContext = pin;
            inContext.folder = dir.string();
            inContext.contextFile = "asm.xass";
            inContext.contextComponent = "comp2";
            Build ctx = rebuild(inContext);
            double topZ = 1e9;
            for (const FaceRec& r : ctx.contextFaces)
                if (r.root == "ctx/" + baseTop) { Bnd_Box box; BRepBndLib::Add(r.face, box); box.SetGap(0); double x0, y0, z0, x1, y1, z1; box.Get(x0, y0, z0, x1, y1, z1); topZ = z1; }
            check(ctx.ok && !ctx.context.IsNull() && near(topZ, 0), "a part edited in its assembly sees the others in its own frame: the block's top at z 0, got " + std::to_string(topZ) + " " + ctx.error);
            bool selfLeftOut = true;
            for (const FaceRec& r : ctx.contextFaces) selfLeftOut = selfLeftOut && r.root.rfind("ctx/comp2/", 0) != 0;
            check(selfLeftOut, "the part itself isn't among its references");
            check(serializeProject(inContext).find("context\t") == std::string::npos, "the context isn't saved while no sketch uses it");
            std::error_code ec;
            std::filesystem::remove_all(dir, ec);
        }
        {
            // Bones: an arm turning on a block's hole, and a box sliding along the arm.
            const std::filesystem::path dir = std::filesystem::temp_directory_path() / "anvil_bones_test";
            std::filesystem::create_directories(dir);
            Part base, arm, box;
            prim(base, "base", Shape::Block, Op::Base, 0, 0, 0, 2, 2, 2);
            prim(base, "hole", Shape::Cylinder, Op::Cut, 0.5, 0.25, 0, 0.25, 2);
            prim(arm, "pin", Shape::Cylinder, Op::Base, 0, 0, 0, 0.25, 1);
            prim(arm, "bar", Shape::Block, Op::Union, 1, 0, 0.8, 3, 0.4, 0.4);
            prim(box, "box", Shape::Block, Op::Base, 0, 0, 0, 0.3, 0.4, 0.3);
            std::string err;
            check(saveProject(base, (dir / "base.anv").string(), &err) && saveProject(arm, (dir / "arm.anv").string(), &err) && saveProject(box, (dir / "box.anv").string(), &err), "bones: parts saved: " + err);
            Part a;
            a.assembly = true;
            a.folder = dir.string();
            Feature c1; c1.id = "comp1"; c1.kind = Kind::Component; c1.op = Op::NewBody; c1.file = "base.anv"; c1.fixed = true; c1.x = c1.y = c1.z = 0; c1.a = c1.b = c1.c = 0;
            Feature c2 = c1; c2.id = "comp2"; c2.file = "arm.anv"; c2.fixed = false; c2.x = 5;
            Feature c3 = c2; c3.id = "comp3"; c3.file = "box.anv"; c3.x = 6; c3.z = 4;
            auto mate = [](const char* id, int type, const std::string& f1, const std::string& f2) {
                Feature m; m.id = id; m.kind = Kind::Mate; m.mateType = type; m.mateFaces = {f1, f2}; m.c = 0;
                return m;
            };
            const std::string holeWall = "comp1/" + face(base, "hole", "wall"), baseTop = "comp1/" + face(base, "base", "top"), baseFront = "comp1/" + face(base, "base", "front");
            const std::string pinWall = "comp2/" + face(arm, "pin", "wall"), pinBottom = "comp2/" + face(arm, "pin", "bottom"), barTop = "comp2/" + face(arm, "bar", "top"), barFront = "comp2/" + face(arm, "bar", "front");
            const std::string boxBottom = "comp3/" + face(box, "box", "bottom"), boxFront = "comp3/" + face(box, "box", "front");
            Feature swing = mate("mate1", Feature::kMateConcentric, holeWall, pinWall), stand = mate("mate2", Feature::kMateCoincident, baseTop, pinBottom);
            Feature on = mate("mate3", Feature::kMateCoincident, barTop, boxBottom), flush = mate("mate4", Feature::kMateCoincident, barFront, boxFront);
            swing.name = "Swing";
            flush.flipNormal = true;
            a.features = {c1, c2, c3, swing, stand, on, flush};
            Out o = make(a);
            const Skeleton& sk = o.m.skeleton;
            auto is = [](double v, double want) { return std::abs(v - want) < 1e-6; };
            check(o.m.ok && sk.bones.size() == 3, "bones: a hinge and a slider make a root and two bones, got " + std::to_string(sk.bones.size()) + " " + o.b.error);
            if (sk.bones.size() == 3) {
                const SkeletonBone &hinge = sk.bones[1], &slide = sk.bones[2];
                const std::array<double, 12> move = o.b.componentMoves["comp2"];
                check(hinge.name == "Swing" && hinge.parent == 0 && sk.boneOf.count("comp2") && sk.boneOf.at("comp2") == 1 && is(hinge.at[3], 0.5) && is(hinge.at[7], 0.25) && is(hinge.at[9], 1),
                      "bones: the hinge's is on the hole's axis, along it: " + hinge.name + " at " + std::to_string(hinge.at[3]) + " " + std::to_string(hinge.at[7]) + " axis z " + std::to_string(hinge.at[9]));
                check(slide.name == "Mate3" && slide.parent == 1 && sk.boneOf.count("comp3") && sk.boneOf.at("comp3") == 2 && is(std::abs(slide.at[1] * move[0] + slide.at[5] * move[4] + slide.at[9] * move[8]), 1),
                      "bones: the slider's hangs from the hinge's and lies along the bar: " + slide.name + " axis " + std::to_string(slide.at[1]) + " " + std::to_string(slide.at[5]) + " " + std::to_string(slide.at[9]));
                check(!sk.boneOf.count("comp1"), "bones: the fixed block goes to the root");
                check(writeFbx(o.m, g_outDir + "/assembly_bones.fbx", &err), "bones: FBX: " + err); // for tools/check_fbx.py
            }
            // An angle holds the hinge still in the assembly; its bone stays on the hinge's axis.
            Part held = a;
            Feature angle = mate("mate5", Feature::kMateAngle, baseFront, barFront);
            angle.c = 30;
            held.features.push_back(angle);
            const Skeleton hs = rebuild(held).skeleton;
            check(hs.bones.size() == 3 && hs.bones[1].name == "Swing" && is(hs.bones[1].at[3], 0.5) && is(hs.bones[1].at[7], 0.25) && is(hs.bones[1].at[9], 1), "bones: a hinge held at an angle keeps its axis");
            // Every kind of mate makes a bone, even on its own.
            for (int type : {(int)Feature::kMateCoincident, (int)Feature::kMateParallel, (int)Feature::kMatePerpendicular, (int)Feature::kMateDistance, (int)Feature::kMateAngle, (int)Feature::kMateConcentric}) {
                const bool round = type == Feature::kMateConcentric;
                Part one = a;
                Feature m = mate("mate1", type, round ? holeWall : baseTop, round ? pinWall : pinBottom);
                m.c = type == Feature::kMateAngle ? 40 : 0.5;
                one.features = {c1, c2, c3, m};
                const Skeleton os = rebuild(one).skeleton;
                check(os.bones.size() == 2 && os.bones[1].parent == 0 && os.boneOf.count("comp2"), "bones: mate kind " + std::to_string(type) + " alone makes one bone, got " + std::to_string(os.bones.size()));
            }
            Part loose = a;
            loose.features = {c1, c2, c3};
            check(rebuild(loose).skeleton.bones.empty() && make(stack()).m.skeleton.bones.empty(), "bones: none without mates");
            std::error_code ec;
            std::filesystem::remove_all(dir, ec);
        }
        {
            Part colored = loftPart;
            colored.colors = {{"sketch:sketch1", 0xFF2080F0u}, {"curve:sketch2:3", 0xFF00FF00u}, {"plane:1", 0xFFFF0000u}, {"axis:axis1", 0xFF808080u}};
            const std::string saved = serializeProject(colored);
            Part back;
            check(parseProject(saved, back, &err) && back.colors == colored.colors && serializeProject(back) == saved, "colors of sketches, curves, planes and axes survive saving: " + err);
            // Color variables: a sketch and a material follow one; changing it changes both, and they survive saving.
            Part vars = colored;
            vars.materials.push_back(Material{"Paint"});
            vars.colorVars.push_back({"Accent", 0xFF3B30FFu});
            vars.colorLinks = {{"sketch:sketch1", "Accent"}, {materialColorKey("Paint"), "Accent"}, {"plane:1", "Gone"}};
            const bool materialMoved = applyColorVars(vars);
            check(materialMoved && vars.colors["sketch:sketch1"] == 0xFF3B30FFu && (colorAt(vars, materialColorKey("Paint")) & 0xFFFFFFu) == 0x3B30FFu && !vars.colorLinks.count("plane:1"),
                  "a color variable sets what follows it, and a link to a missing variable goes");
            findColorVar(vars, "Accent")->rgba = 0xFF00FF00u;
            applyColorVars(vars);
            check(vars.colors["sketch:sketch1"] == 0xFF00FF00u && (colorAt(vars, materialColorKey("Paint")) & 0xFFFFFFu) == 0x00FF00u, "changing a color variable changes all that follow it");
            const std::string withVars = serializeProject(vars);
            Part backVars;
            check(parseProject(withVars, backVars, &err) && backVars.colorLinks == vars.colorLinks && backVars.colorVars.size() == 1 && serializeProject(backVars) == withVars,
                  "color variables and links survive saving: " + err);
            for (unsigned c : {0xFF000000u, 0xFFFFFFFFu, 0xFF3B30FFu, 0x80A01020u, 0xFF0D9EABu}) { // every byte back through HSB and HSL
                float h, s, v, sl, l, s2, v2;
                rgbToHsv(unpackColor(c), h, s, v);
                hsvToHsl(s, v, sl, l);
                hslToHsv(sl, l, s2, v2);
                check(packColor(hsvToColor3(h, s2, v2), colorAlpha(c)) == c, "a color goes through HSB and HSL unchanged: " + colorHex(c, true));
                unsigned parsed = 0xFF000000u; // a hex without alpha keeps this one
                check(parseColorHex(colorHex(c, true), parsed) && parsed == c, "a color goes through hex unchanged: " + colorHex(c, true));
            }
            unsigned shortHex = 0xFF000000u;
            check(parseColorHex("#f80", shortHex) && shortHex == 0xFF0088FFu, "#f80 reads as #FF8800");
        }
        {
            Part pictured = loftPart;
            SkPicture pic;
            pic.id = pictured.sketches[0].nextId++;
            pic.file = "D:\\Refs\\side view 2.png";
            pic.x = 1.5; pic.y = -2; pic.width = 40; pic.height = 22.5; pic.angle = 12; pic.lockAspect = false; pic.transparency = 35;
            pictured.sketches[0].pictures.push_back(pic);
            const std::string saved = serializeProject(pictured);
            Part back;
            const bool read = parseProject(saved, back, &err);
            const SkPicture* got = read && !back.sketches.empty() && back.sketches[0].pictures.size() == 1 ? &back.sketches[0].pictures[0] : nullptr;
            check(got && got->file == pic.file && got->id == pic.id && got->width == 40 && got->height == 22.5 && got->angle == 12 && !got->lockAspect &&
                  got->transparency == 35 && got->x == 1.5 && got->y == -2 && serializeProject(back) == saved, "a sketch picture survives saving: " + err);
            const Out with = make(pictured), without = make(loftPart);
            check(with.b.ok && without.b.ok && with.m.faces.size() == without.m.faces.size() && with.m.faces.size() > 0, "a picture changes nothing in the part");
        }
        { // formulas written on a sketch
            Part p = loftPart;
            const std::string in = p.sketches[0].id;
            SkFormula f;
            f.x = 1.5; f.y = -2; f.size = 24; f.show = 0;
            std::string why;
            const int theta = setFormula(p, in, f, "\xCE\xB8 = 30", {}, &why);
            check(theta && p.variables.size() == loftPart.variables.size() + 1, "a formula makes its variable: " + why);
            const int force = setFormula(p, in, f, "F_x = m \xC3\x97 9,81 * sin(theta)", {{"m", "12"}}, &why);
            double v = 0;
            check(force && variableValue(p, "F_x", v) && std::abs(v - 58.86) < 1e-9, "a formula calculates, a decimal comma and a new value included: " + why + " " + std::to_string(v));
            auto latex = [&](int id) { for (const SkFormula& k : p.sketches[0].formulas) if (k.id == id) return formulaLatex(p, k); return std::string(); };
            check(latex(theta) == "\\theta = 30^{\\circ}", "an angle shows its degrees: " + latex(theta));
            check(latex(force) == "F_{\\mathrm{x}} = m \\cdot 9.81 \\cdot \\sin \\theta = \\mathbf{58.86}", "a formula reads as an equation: " + latex(force));
            f.id = theta;
            check(setFormula(p, in, f, "theta = 90", {}, &why) == theta && variableValue(p, "F_x", v) && std::abs(v - 117.72) < 1e-9, "changing a formula changes those using it");
            f.id = 0;
            const std::string before = serializeProject(p);
            for (const char* bad : {"x = ", "x = 2 +", "x = (2", "2x = 3", "x = y", "theta = F_x", "a = b = c", ""}) check(!setFormula(p, in, f, bad, {}, &why) && !why.empty() && serializeProject(p) == before, std::string("a formula that doesn't work changes nothing: ") + bad);
            check(setFormula(p, in, f, "sqrt(theta) / 2", {}, &why) != 0, "a formula without a name: " + why);
            check(latex(p.sketches[0].formulas.back().id) == "\\frac{\\sqrt{\\theta}}{2} = \\mathbf{4.74342}", "and how it reads: " + latex(p.sketches[0].formulas.back().id));
            const std::string saved = serializeProject(p);
            Part back;
            check(parseProject(saved, back, &err) && serializeProject(back) == saved && back.sketches[0].formulas.size() == 3 && back.sketches[0].formulas[0].var == "theta" && back.sketches[0].formulas[1].size == 24, "formulas survive saving: " + err);
            check(renameVariable(p, "theta", "angle", &why) && p.sketches[0].formulas[0].var == "angle" && p.sketches[0].formulas[2].expr == "sqrt(angle) / 2", "renaming a variable renames it in formulas");
            const Out with = make(p), without = make(loftPart);
            check(with.b.ok && without.b.ok && with.m.faces.size() == without.m.faces.size(), "formulas change nothing in the part");
            auto reads = [&](const char* e) { return formulaLatex(loftPart, "", e, 1); };
            check(reads("-(2+3)*4") == "-\\left(2+3\\right) \\cdot 4", std::string("brackets: ") + reads("-(2+3)*4"));
            check(reads("(1+2)^2") == "\\left(1+2\\right)^{2}", std::string("power of a sum: ") + reads("(1+2)^2"));
            check(reads("2-(3-4)") == "2-\\left(3-4\\right)", std::string("taking away a difference: ") + reads("2-(3-4)"));
            check(reads("-2^2") == "-2^{2}", std::string("minus a power: ") + reads("-2^2"));
            check(reads("cos(60)/(1+abs(-3))") == "\\frac{\\cos 60}{1+\\left|-3\\right|}", std::string("a fraction: ") + reads("cos(60)/(1+abs(-3))"));
        }
        auto unitBlock = [](double x) { Part b; prim(b, "cube1", Shape::Block, Op::Base, x, 0, 0, 1, 1, 1); return b; };
        Feature mirror; mirror.id = "mirror1"; mirror.kind = Kind::Mirror; mirror.op = Op::Union;
        PlaneRef yz; yz.type = PlaneRef::Plane; yz.key = "2";
        mirror.planeRefs = {yz};
        Part m = unitBlock(3); m.features.push_back(mirror);
        Out mo = make(m);
        healthy(mo, "a mirrored part");
        check(std::abs(mo.c.volume - 2) < 1e-6, "mirroring a part doubles it, got " + std::to_string(mo.c.volume));
        Feature linear; linear.id = "linear1"; linear.kind = Kind::LinearPattern; linear.op = Op::Union; linear.a = 3; linear.b = 2; linear.axis = 0;
        Part lp = unitBlock(0); lp.features.push_back(linear);
        Out lo = make(lp);
        healthy(lo, "a linear pattern");
        check(std::abs(lo.c.volume - 3) < 1e-6, "3 copies have 3 times the volume, got " + std::to_string(lo.c.volume));
        Feature circular; circular.id = "circular1"; circular.kind = Kind::CircularPattern; circular.op = Op::Union; circular.a = 4; circular.b = 360; circular.axis = 2;
        Part cp = unitBlock(3); cp.features.push_back(circular);
        Out co = make(cp);
        healthy(co, "a circular pattern");
        check(std::abs(co.c.volume - 4) < 1e-6, "4 around a full turn have 4 times the volume, got " + std::to_string(co.c.volume));
        // A partial preview makes one copy, where the full pattern would put it, and never reaches the file.
        Part partialCircle = cp;
        partialCircle.firstCopyOnly = "circular1";
        Out pc = make(partialCircle);
        healthy(pc, "a pattern previewing its first copy");
        check(std::abs(pc.c.volume - 2) < 1e-6, "a partial pattern is the source and one copy, got " + std::to_string(pc.c.volume));
        double copyY = 0;
        for (const Vert& v : pc.m.verts) copyY = std::max(copyY, v.p[1]);
        check(std::abs(copyY - 3.5) < 1e-6, "its copy is a quarter turn away, reaching y 3.5, got " + std::to_string(copyY));
        check(serializeProject(partialCircle) == serializeProject(cp), "a partial preview isn't saved");
        // A pattern of one cut repeats the hole, not the part.
        Part holes;
        prim(holes, "cube1", Shape::Block, Op::Base, 0, 0, 0, 10, 2, 1);
        prim(holes, "cylinder1", Shape::Cylinder, Op::Cut, -3, 0, -1, 0.5, 3);
        Feature row; row.id = "linear1"; row.kind = Kind::LinearPattern; row.op = Op::Union; row.a = 3; row.b = 3; row.axis = 0; row.patternTargets = {"cylinder1"};
        holes.features.push_back(row);
        Out ho = make(holes);
        healthy(ho, "a pattern of holes");
        const double expect = 20 - 3 * 3.14159265358979 * 0.25;
        check(std::abs(ho.c.volume - expect) < 0.05, "3 holes are cut, volume " + std::to_string(ho.c.volume) + " against " + std::to_string(expect));
        // A pattern of a pattern repeats that pattern's copies: holes at -3 and 0, then the copy at 0 moved to 3.
        Part twice = holes;
        twice.features.back().a = 2;
        Feature again = twice.features.back(); again.id = "linear2"; again.patternTargets = {"linear1"};
        twice.features.push_back(again);
        Out tw = make(twice);
        healthy(tw, "a pattern of a pattern");
        check(std::abs(tw.c.volume - expect) < 0.05, "a pattern of a pattern cuts 3 holes, volume " + std::to_string(tw.c.volume) + " against " + std::to_string(expect));
    }
    // Sizes and places are in the shapes' sketches now: a cylinder's circle, a cone's profile points, a sketch's origin.
    auto setRadius = [](Part& p, const std::string& id, double r) { for (SkEntity& e : sketchOf(p, id)->entities) if (e.type == SkType::Circle) e.r = r; };
    auto setConeBase = [](Part& p, const std::string& id, double from, double to) { for (SkPoint& q : sketchOf(p, id)->points) if (std::abs(q.x - from) < 1e-9 && std::abs(q.y) < 1e-9) q.x = to; };
    std::puts("[4] Edits: settings survive, mesh and UVs follow");
    {
        Part p = stack(); auto* w = feat(p, "cylinder1"); w->sides = 12; w->sidesExplicit = true;
        Out base = make(p); healthy(base, "before edit");
        setRadius(p, "cylinder1", 0.9); setConeBase(p, "cone1", 0.6, 0.9); Out o = make(p); healthy(o, "radius edit");
        check(rootTris(o, face(p, "cylinder1", "wall")) == 24, "12 sides survive a radius edit");
        feat(p, "cylinder1")->c = 3; sketchOf(p, "cone1")->origin[2] = 5; Out h = make(p); healthy(h, "height edit");
        p.scale = 2.5; Out s = make(p); healthy(s, "uniform scale");
        check(s.m.atlas >= h.m.atlas, "scaling up keeps density, so the atlas grows");
    }
    std::puts("[5] Overlap cases");
    {
        StackOptions o; o.cylX = o.coneX = 0.5;
        healthy(make(stack(o)), "off-center");
        o.cylX = o.coneX = 1.0;
        { Part p = stack(o); Out m = make(p); healthy(m, "hanging over the edge"); check(hasRoot(m, face(p, "cylinder1", "wall")), "hanging wall keeps its name"); }
        StackOptions through; through.cylZ = -1; through.cylH = 4; through.coneZ = 3;
        { Part p = stack(through); Out m = make(p); healthy(m, "through the block");
          int pieces = 0; for (const auto& f : m.m.faces) if (f.root == face(p, "cylinder1", "wall")) ++pieces;
          check(pieces == 2, "wall splits into 2 pieces, got " + std::to_string(pieces)); }
        StackOptions tilted; tilted.cylTilt = 25; tilted.cylZ = 1.5; tilted.coneZ = 2.5; tilted.coneY = -0.5; tilted.coneTilt = 25;
        healthy(make(stack(tilted)), "tilted");
        StackOptions hole; hole.cylOp = Op::Cut; hole.cylZ = -1; hole.cylH = 4; hole.cone = false;
        healthy(make(stack(hole)), "hole through the block");
    }
    std::puts("[6] Seams");
    {
        Part p = stack(); Out o;
        const std::string top = face(p, "cube1", "top"), front = face(p, "cube1", "front"), wall = face(p, "cylinder1", "wall"), coneWall = face(p, "cone1", "wall");
        p = stack(); p.edgeModes[edgeKey(top, front)] = EdgeMode::NoSeam; o = make(p); healthy(o, "hinged block faces");
        check(o.m.islands.size() == 7, "joining two flat faces leaves 7 islands, got " + std::to_string(o.m.islands.size()));
        // A ring between faces round one axis joins as one strip (joinRings); the cone runs to its tip, so it stretches,
        // which is said. Density isn't checked there: that stretch is the point of the warning.
        p = stack(); p.edgeModes[edgeKey(wall, coneWall)] = EdgeMode::NoSeam; o = make(p);
        check(o.m.ok && o.c.closed() && o.c.uvOverlaps == 0 && o.c.islandOverlaps == 0 && o.c.volume > 0, "cylinder and cone joined: a valid mesh");
        check(anyIssue(o, "stretches across") && o.m.islands.size() == 7, "a ring between a cylinder and a cone joins them, with the stretch said, islands " + std::to_string(o.m.islands.size()));
        p = stack(); p.edgeModes[edgeKey(top, wall)] = EdgeMode::NoSeam; o = make(p); healthy(o, "refused curved join");
        check(anyIssue(o, "stays a seam") && o.m.islands.size() == 8, "a circle between a flat face and a wall is refused with a warning, islands " + std::to_string(o.m.islands.size()));
        p = stack(); p.edgeModes[edgeKey(wall, wall)] = EdgeMode::NoSeam; o = make(p); healthy(o, "refused wall seam removal");
        check(anyIssue(o, "has to stay"), "removing a wall's only seam is refused with a warning");
        p = stack(); p.edgeModes[edgeKey(top, "nothing/here")] = EdgeMode::NoSeam; o = make(p); healthy(o, "orphan seam");
        check(anyIssue(o, "no matching edge"), "orphaned setting is flagged, not dropped");
    }
    std::puts("[7] Fillets");
    {
        Part p = stack();
        const std::string front = face(p, "cube1", "front"), right = face(p, "cube1", "right"), top = face(p, "cube1", "top"), bottom = face(p, "cube1", "bottom");
        Feature fl; fl.id = "fillet1"; fl.kind = Kind::Fillet; fl.radius = 0.2; fl.sides = 24; fl.edges = {{front, right}};
        p.features.push_back(fl); Out o = make(p); healthy(o, "fillet on a straight edge");
        const FaceStat* b = nullptr; for (const auto& f : o.m.faces) if (f.feature == "fillet1") b = &f;
        check(b != nullptr, "fillet face exists");
        if (b) { std::printf("  blend surface: %s, %d tris, id %s\n", b->surface.c_str(), b->tris, b->id.c_str()); check(b->tris == 12, "90 degrees at 24 per turn gives 6 segments, 12 tris; got " + std::to_string(b->tris)); }
        setRadius(p, "cylinder1", 0.7); setConeBase(p, "cone1", 0.6, 0.7); Out e = make(p); healthy(e, "edit under a fillet");
        check(hasRoot(e, "fillet1/" + edgeKey(front, right)), "fillet name survives an earlier edit");

        Part q = stack(); Feature j; j.id = "fillet2"; j.kind = Kind::Fillet; j.radius = 0.1; j.sides = 24; j.edges = {{face(q, "cylinder1", "wall"), top}};
        q.features.push_back(j); Out t = make(q);
        if (t.b.ok && t.m.ok) { healthy(t, "fillet on the circular joint"); for (const auto& f : t.m.faces) if (f.feature == "fillet2") std::printf("  joint blend: %s, %d tris, density varies %.1f%%\n", f.surface.c_str(), f.tris, f.stretch * 100); }
        else check(false, "circular joint fillet: " + t.b.error + " " + issuesText(t));

        Part big = stack(); Feature bad; bad.id = "fillet3"; bad.kind = Kind::Fillet; bad.radius = 5; bad.edges = {{front, right}}; big.features.push_back(bad);
        Build bb = rebuild(big);
        check(!bb.ok && !bb.error.empty(), "an impossible fillet reports an error, so the app keeps the last good result");
        Part gone = stack(); Feature miss; miss.id = "fillet4"; miss.kind = Kind::Fillet; miss.radius = 0.1; miss.edges = {{top, bottom}}; gone.features.push_back(miss);
        Out g = make(gone); healthy(g, "missing fillet edge"); check(anyIssue(g, "inactive"), "a lost fillet edge is flagged");
    }
    std::puts("[8] Determinism and export");
    {
        Part p = stack(); Out a = make(p), b = make(p);
        check(meshHash(a.m) == meshHash(b.m), "two rebuilds give identical bytes");
        std::string err;
        check(writeGlb(a.m, g_outDir + "/01_stack_union.glb", &err), "glb export: " + err);
    }
}

// Failing parts become project files, so each can be reloaded with --diag and kept as a test.
static std::string g_failDir = "build/fails";
static std::map<std::string, int> g_dumped;
static void dumpPart(const Part& p, const std::string& category) {
    int& n = g_dumped[category];
    if (n >= 8) return;
    std::filesystem::create_directories(g_failDir);
    saveProject(p, g_failDir + "/" + category + "_" + std::to_string(++n) + ".anv");
}

static void projects() {
    std::puts("[P] Project files");
    Part p = stack();
    auto* w = feat(p, "cylinder1");
    w->sides = 12; w->sidesExplicit = true; w->seamDeg = 37.123456789012345; w->extraSeamsDeg = {181.5, 275.25}; w->c = 1.0 / 3.0 + 1.2; sketchOf(p, "cone1")->origin[2] = 2 + w->c;
    p.features.push_back(blend("fillet1", Kind::Fillet, 0.1, {{face(p, "cylinder1", "wall"), face(p, "cube1", "top")}}));
    p.features.push_back(blend("chamfer1", Kind::Chamfer, 0.05, {{face(p, "cube1", "front"), face(p, "cube1", "right")}}));
    p.edgeModes[edgeKey(face(p, "cube1", "top"), face(p, "cube1", "back"))] = EdgeMode::NoSeam;
    p.idCounters["cube"] = 7;
    p.scale = 1.25; p.pxPerMeter = 512; p.paddingPx = 4;
    // Feature tree folders: a gap inside a folder joins it, a second run leaves it, a missing folder and an empty one go.
    p.folders = {{"folder1", "Base shapes"}, {"folder2", ""}, {"folder3", ""}};
    p.features[0].folder = p.features[2].folder = "folder1";
    p.features[3].folder = "folder2";
    p.features[4].folder = "folder1"; // a second run of folder1, after folder2
    p.features.push_back(p.features[0]);
    p.features.back().id = "cube9";
    p.features.back().folder = "folder9"; // no such folder
    tidyFolders(p);
    check(p.features[1].folder == "folder1" && p.features[2].folder == "folder1", "a feature between two of a folder joins it");
    check(p.features[3].folder == "folder2" && p.features[4].folder.empty(), "a folder keeps its first run only");
    check(p.features[5].folder.empty(), "a missing folder is dropped");
    check(p.folders.size() == 2 && folderName(p, p.folders[0]) == "Base shapes" && folderName(p, p.folders[1]) == "Folder2", "empty folders go");
    p.features.pop_back();
    {
        // Nested folders, moves in the tree that refuse to break a reference, and where an unused sketch stands.
        // Features: cube1, cylinder1, cone1, fillet1 (on cube1 and cylinder1), chamfer1 (on cube1).
        Part t = p;
        t.folders.clear();
        for (Feature& f : t.features) f.folder.clear();
        const std::string outer = addTreeFolder(t, ""), inner = addTreeFolder(t, outer);
        t.features[0].folder = outer;
        t.features[1].folder = t.features[2].folder = inner;
        tidyFolders(t);
        check(t.folders.size() == 2 && folderFeatureCount(t, outer) == 3 && folderFeatureCount(t, inner) == 2 &&
              folderChain(t, inner) == std::vector<std::string>{outer, inner}, "tree folders nest, and count their subfolders' features");
        check(featureUses(t, t.features[3]) == std::set<std::string>{"cube1", "cylinder1"} && featureUses(t, t.features[2]).empty(),
              "a feature uses the features whose faces it names");
        std::string why;
                const bool refused = !moveTreeItems(t, {"fillet1"}, {}, 0, "", &why); // the message is built after the move
        check(refused && !why.empty() && t.features[3].id == "fillet1", "a feature can't move above one it uses: " + why);
        check(moveTreeItems(t, {"cone1"}, {}, 5, "", &why) && t.features[4].id == "cone1" && t.features[4].folder.empty() &&
              folderFeatureCount(t, inner) == 1, "a feature nothing uses moves to the end, out of its folders: " + why);
        check(!moveTreeItems(t, {}, {outer}, 0, inner, &why), "a folder can't go inside itself");
        check(!moveTreeItems(t, {}, {inner}, 5, "", &why) && t.features[1].id == "cylinder1",
              "a folder moved whole can't pass a feature using one of its features");
        check(moveTreeItems(t, {"chamfer1"}, {}, 1, outer, &why) && t.features[1].id == "chamfer1" && t.features[1].folder == outer &&
              folderFeatureCount(t, outer) == 3, "a feature dropped into a folder joins it there: " + why);
        // Gathering picked rows that aren't next to each other into a new folder.
        const std::string made = addTreeFolder(t, "");
        check(moveTreeItems(t, {"cube1", "cone1"}, {}, 0, made, &why) && t.features[0].folder == made && t.features[1].id == "cone1" &&
              t.features[1].folder == made, "a new folder from picked rows brings them together: " + why);
        {
            Part tinted = t, back;
            tinted.colors[folderColorKey(made)] = 0xFF3060E0;
            std::string error;
            check(parseProject(serializeProject(tinted), back, &error) && back.colors == tinted.colors, "a tree folder's color is saved: " + error);
            for (Feature& f : tinted.features) if (f.folder == made) f.folder.clear();
            tidyFolders(tinted);
            check(!tinted.colors.count(folderColorKey(made)), "a tree folder that goes takes its color with it");
        }
        {
            // Annotations in tree folders of their own, with a sketch dimension's look on a feature's value.
            Part n = t;
            SkConstraint& depth = n.features[0].annotations["sx"];
            depth.annotation = kAnnotShown;
            depth.offU = 0.25;
            const std::string group = addTreeFolder(n, "");
            const std::string key = annotKey(n.features[0].id, "sx");
            check(moveTreeItems(n, {}, {}, 0, group, &why, {key}) && annotationByKey(n, key)->folder == group, "an annotation goes in a tree folder: " + why);
            tidyFolders(n);
            check(n.folders.size() == t.folders.size() + 1, "a folder holding only annotations stays");
            check(!moveTreeItems(n, {}, {}, 0, outer, &why, {key}) && annotationByKey(n, key)->folder == group, "an annotation can't go in a folder of features");
            check(!moveTreeItems(n, {n.features[0].id}, {}, 0, group, &why), "a feature can't go in a folder of annotations");
            Part read;
            std::string saved = serializeProject(n), bad;
            check(parseProject(saved, read, &bad) && serializeProject(read) == saved && annotationByKey(read, key) &&
                  *annotationByKey(read, key) == *annotationByKey(n, key), "an annotation's place and folder survive saving: " + bad);
            check(moveTreeItems(n, {}, {}, 0, "", &why, {key}) && annotationByKey(n, key)->folder.empty(), "an annotation comes out of its folder: " + why);
            tidyFolders(n);
            check(n.folders.size() == t.folders.size(), "a folder its last annotation left goes");
        }
        Sketch ref;
        ref.id = "ref1";
        ref.after = kSketchAtTop;
        t.sketches.push_back(ref);
        check(sketchSlot(t, t.sketches.back()) == -1, "an unused sketch made first stays before the features");
        t.sketches.back().after = "fillet1";
        int fillet = 0;
        for (int i = 0; i < (int)t.features.size(); ++i) if (t.features[i].id == "fillet1") fillet = i;
        check(sketchSlot(t, t.sketches.back()) == fillet, "an unused sketch stands after the feature it was made after");
        t.sketches.back().after.clear();
        t.sketches.back().plane = 3;
        t.sketches.back().face = "fillet1/blend0";
        check(sketchSlot(t, t.sketches.back()) == fillet, "an older file's unused sketch stands after the feature it's on");
        check(sketchNeeds(t, t.sketches.back()) == fillet, "a sketch can't be dragged above the feature it sits on");
        t.sketches.back().after = "cylinder1";
        t.sketches.back().folder = inner;
        Part back;
        std::string text = serializeProject(t), err;
        check(parseProject(text, back, &err) && serializeProject(back) == text && back.folders.size() == t.folders.size() &&
              folderChain(back, inner).size() == 2 && back.sketches.back().after == "cylinder1" && back.sketches.back().folder == inner, "nested folders and sketch places survive saving: " + err);
    }

    std::string text = serializeProject(p), err;
    Part q;
    check(parseProject(text, q, &err), "project parses: " + err);
    check(serializeProject(q) == text, "serialize, parse, serialize is identical");
    check(q.folders.size() == 2 && q.folders[0].name == "Base shapes" && q.features[0].folder == "folder1" && q.features[2].folder == "folder1", "folders survive saving");
    Out a = make(p), b = make(q);
    healthy(b, "loaded project");
    check(a.b.ok && b.b.ok && a.m.ok && b.m.ok && meshHash(a.m) == meshHash(b.m), "a loaded part rebuilds to identical bytes");
    check(q.idCounters["cube"] == 7, "id counters survive, so deleted ids aren't reused");

    std::string path = g_outDir + "/_roundtrip.anv";
    check(saveProject(p, path, &err), "save: " + err);
    Part r;
    check(loadProject(path, r, &err) && serializeProject(r) == text, "disk round trip: " + err);
    std::filesystem::remove(path);
    check(!std::filesystem::exists(path + ".tmp"), "no temporary file is left behind");
    check(!loadProject(path, r, &err), "a missing file is an error");
    check(serializeProject(r) == text, "a failed load leaves the open part untouched");

    Part keep = p;
    for (const char* bad : {"", "hello\n", "CMPROJECT\t99\n", "CMPROJECT\t1\nfeature\tx\n", "CMPROJECT\t1\nscale\tabc\n",
                            "CMPROJECT\t1\nmystery\t1\n", "CMPROJECT\t1\nedge\ta\tb\n"}) {
        check(!parseProject(bad, keep), std::string("bad project is rejected: ") + bad);
        check(serializeProject(keep) == text, "a rejected file changes nothing");
    }
    Part twice = stack();
    twice.features[1].id = twice.features[0].id;
    check(!parseProject(serializeProject(twice), keep), "duplicate feature ids are rejected");
}

// A fillet on a whole circle in a part in meters (4.4 mm, so 0.0044 units): the kernel made it in 5 pieces whose section
// ends fused into one point with a 5 mm tolerance, the fillet's edges crossing in an X. Blends are now built on a copy
// scaled to the part's units.
// Every fillet and chamfer type on one edge of a box, by the volume each takes away, known exactly for a square edge.
// The hand-built circle (an asymmetric fillet with equal sides) must match the kernel's.
static void blendTypes() {
    std::puts("[G] Fillet and chamfer types");
    auto removed = [](Feature blendFeature, double sx, double sy, double sz, const char* what) {
        Part p;
        prim(p, "cube1", Shape::Block, Op::Base, 0, 0, 0, sx, sy, sz);
        blendFeature.edges = {};
        if (blendFeature.blendType < 2 || blendFeature.kind == Kind::Chamfer) blendFeature.edges = {{face(p, "cube1", "top"), face(p, "cube1", "front")}};
        else if (blendFeature.blendType == 2) { blendFeature.faceSet1 = {face(p, "cube1", "top")}; blendFeature.faceSet2 = {face(p, "cube1", "front")}; }
        else { blendFeature.faceSet1 = {face(p, "cube1", "front")}; blendFeature.faceSetCenter = {face(p, "cube1", "top")}; blendFeature.faceSet2 = {face(p, "cube1", "back")}; }
        p.features.push_back(blendFeature);
        Build b = rebuild(p);
        check(b.ok, std::string(what) + " builds: " + b.error);
        Part back;
        std::string err;
        check(parseProject(serializeProject(p), back, &err) && serializeProject(back) == serializeProject(p), std::string(what) + " saves and loads the same: " + err);
        if (!b.ok) return -1.0;
        GProp_GProps g;
        BRepGProp::VolumeProperties(b.shape, g);
        return sx * sy * sz - g.Mass();
    };
    auto near = [](double got, double want, double rel, const char* what) {
        check(std::abs(got - want) <= rel * want, std::string(what) + ": takes away " + std::to_string(got) + ", expected " + std::to_string(want));
    };
    const double pie = 1 - 3.14159265358979323846 / 4, L = 2;
    Feature f = blend("fillet1", Kind::Fillet, 0.2, {});
    near(removed(f, 2, 2, 2, "constant fillet"), pie * 0.04 * L, 0.01, "constant fillet");
    Feature a = f; a.asymmetric = true; a.radius2 = 0.2;
    near(removed(a, 2, 2, 2, "hand-built circle"), pie * 0.04 * L, 0.01, "the hand-built circle, as the kernel's");
    // The hand-built edge is rebuilt in the faces round it, no boolean: the volume is exact, also when the radius is the
    // whole height of a face, which then goes into the blend entirely.
    near(removed(a, 2, 2, 2, "hand-built circle, exact"), pie * 0.04 * L, 1e-7, "the hand-built circle, exactly");
    near(removed(a, 2, 2, 0.2, "hand-built circle as high as the face"), pie * 0.04 * L, 1e-7, "the hand-built circle as high as the face it ends");
    {
        Part p;
        prim(p, "cube1", Shape::Block, Op::Base, 0, 0, 0, 2, 2, 2);
        Feature named = a; named.edges = {{face(p, "cube1", "top"), face(p, "cube1", "front")}};
        p.features.push_back(named);
        Build b = rebuild(p);
        int faces = 0, wellNamed = 0;
        for (const FaceRec& rec : b.faces) if (rec.feature == "fillet1") { ++faces; wellNamed += rec.root == "fillet1/" + edgeKey(face(p, "cube1", "top"), face(p, "cube1", "front")); }
        check(faces == 1 && wellNamed == 1, "the hand-built round is one face named by its edge, as the kernel's: " + std::to_string(faces) + " faces, " + std::to_string(wellNamed) + " named so");
    }
    a.radius2 = 0.1;
    near(removed(a, 2, 2, 2, "asymmetric fillet"), pie * 0.2 * 0.1 * L, 0.01, "asymmetric fillet, a quarter ellipse");
    Feature r = f; r.profile = 1; r.rho = 0.5;
    near(removed(r, 2, 2, 2, "conic rho 0.5"), 0.04 / 6 * L, 0.01, "conic rho 0.5, a parabola");
    for (const double rho : {0.01, 0.05, 0.3, 0.7, 0.95, 0.99}) { // on the surface itself: the kernel's volume is far out on a conic this close to its corner
        Part p;
        prim(p, "cube1", Shape::Block, Op::Base, 0, 0, 0, 2, 2, 2);
        Feature at = r; at.rho = rho; at.edges = {{face(p, "cube1", "top"), face(p, "cube1", "front")}};
        p.features.push_back(at);
        const Build b = rebuild(p);
        // A conic with legs a, c from its corner: at x along one and y along the other (as parts of 0.2), 4 w^2 x y = (1 - x - y)^2.
        const double w = rho / (1 - rho);
        double worst = 1, least = 1, most = 0;
        for (const FaceRec& rec : b.faces) if (rec.feature == "fillet1") {
            double u0, u1, v0, v1;
            BRepTools::UVBounds(rec.face, u0, u1, v0, v1);
            const Handle(Geom_Surface) S = BRep_Tool::Surface(rec.face);
            Bnd_Box all;
            BRepBndLib::AddOptimal(b.shape, all, false, false);
            double x0, y0, z0, x1, y1, z1;
            all.Get(x0, y0, z0, x1, y1, z1);
            y0 = std::round(y0); y1 = std::round(y1); z1 = std::round(z1); // the block's own: the box is a hair larger
            worst = 0;
            for (int i = 0; i <= 40; ++i) for (int k = 0; k <= 40; ++k) {
                const gp_Pnt q = S->Value(u0 + (u1 - u0) * i / 40, v0 + (v1 - v0) * k / 40);
                const double x = std::min(q.Y() - y0, y1 - q.Y()) / 0.2, y = (z1 - q.Z()) / 0.2;
                worst = std::max(worst, std::abs(2 * w * std::sqrt(std::max(x * y, 0.0)) - std::abs(1 - x - y)));
                least = std::min(least, x); most = std::max(most, x);
            }
        }
        check(b.ok && worst < 1e-5 && least < 1e-6 && most > 1 - 1e-6, "conic rho " + std::to_string(rho) + " is that curve all along, from one face to the other: off by " + std::to_string(worst) + ", from " + std::to_string(least) + " to " + std::to_string(most) + " " + b.error);
    }
    for (const double rho : {0.0, 1.0, 1.5}) { // no such curve
        Part p;
        prim(p, "cube1", Shape::Block, Op::Base, 0, 0, 0, 2, 2, 2);
        Feature bad = r; bad.rho = rho; bad.edges = {{face(p, "cube1", "top"), face(p, "cube1", "front")}};
        p.features.push_back(bad);
        const Build b = rebuild(p);
        check(!b.ok && b.error.find("rho") != std::string::npos, "rho " + std::to_string(rho) + " is refused and says so: " + b.error);
    }
    for (const FieldInfo& info : fieldsOf(Kind::Fillet)) if (std::string(info.key) == "rho") check(info.min == Feature::kLeastRho && info.max == Feature::kMostRho && info.ratio, "rho's box holds it between 0 and 1");
    Feature cc = f; cc.profile = 3;
    const double ccGot = removed(cc, 2, 2, 2, "curvature continuous");
    check(ccGot > 0.2 * pie * 0.04 * L && ccGot < 0.02 * L, "curvature continuous lies between the corner and the chord, takes away " + std::to_string(ccGot));
    Feature cr = f; cr.profile = 2; cr.conicRadius = 0.15;
    check(removed(cr, 2, 2, 2, "conic radius") > 0, "conic radius takes something away");
    Feature v = f; v.blendType = 1; v.radius = 0.1; v.radius2 = 0.3; v.straightTransition = true;
    near(removed(v, 2, 2, 2, "variable fillet"), pie * (0.01 + 0.03 + 0.09) / 3 * L, 0.03, "variable fillet 0.1 to 0.3");
    Feature ff = f; ff.blendType = 2;
    near(removed(ff, 2, 2, 2, "face fillet"), pie * 0.04 * L, 0.01, "face fillet between the faces of the edge");
    Feature fr = f; fr.blendType = 3;
    near(removed(fr, 2, 0.4, 1, "full round"), (0.4 * 0.2 - 3.14159265358979323846 * 0.04 / 2) * L, 0.01, "full round over a 0.4 rib");
    Feature c = blend("chamfer1", Kind::Chamfer, 0.2, {});
    c.blendType = 1; c.radius2 = 0.1;
    near(removed(c, 2, 2, 2, "distance-distance chamfer"), 0.5 * 0.2 * 0.1 * L, 0.01, "distance-distance chamfer");
    c.blendType = 2; c.chamferAngle = 30;
    near(removed(c, 2, 2, 2, "angle-distance chamfer"), 0.5 * 0.2 * 0.2 * std::tan(3.14159265358979323846 / 6) * L, 0.01, "angle-distance chamfer");
    c.blendType = 3;
    near(removed(c, 2, 2, 2, "offset face chamfer"), 0.5 * 0.04 * L, 0.01, "offset face chamfer on a square edge");
    { // A hollow corner whose wall is as high as the radius. An L, 2 long in y: a floor block 2 x 2 x 1 with a step 1 wide
      // and r high on its right half, so the step's left wall (x = 0, z from 1 to 1 + r) meets the floor at z = 1. The round's
      // axis is at x = -r, z = 1 + r: it touches the floor at x = -r and the wall at z = 1 + r, its far edge, so the wall is
      // used up. Across the edge it fills the r x r square less a quarter disc, r^2 - pi r^2 / 4, all along L = 2 (both
      // ends are flat and square to it): it adds exactly (1 - pi/4) r^2 L.
        const double r = 0.3, before = 2 * 2 * 1 + 1 * 2 * r, want = pie * r * r * L;
        for (const bool byHand : {false, true}) { // the plain fillet, then the one Argon always builds itself
            const std::string what = std::string("a hollow corner's fillet as high as its wall, ") + (byHand ? "hand-built" : "plain");
            Part p;
            prim(p, "cube1", Shape::Block, Op::Base, 0, 0, 0, 2, 2, 1);
            prim(p, "cube2", Shape::Block, Op::Union, 0.5, 0, 1, 1, 2, r);
            const std::string wall = face(p, "cube2", "left");
            auto wallFaces = [&](const Build& b) { int n = 0; for (const FaceRec& rec : b.faces) n += rec.root == wall; return n; };
            check(wallFaces(rebuild(p)) == 1, what + ": the wall is there without it");
            Feature hollow = blend("fillet1", Kind::Fillet, r, {{face(p, "cube1", "top"), wall}});
            if (byHand) { hollow.asymmetric = true; hollow.radius2 = r; }
            p.features.push_back(hollow);
            const Build b = rebuild(p);
            check(b.ok, what + ": builds: " + b.error);
            if (!b.ok) continue;
            GProp_GProps g; BRepGProp::VolumeProperties(b.shape, g, 1e-12);
            const double added = g.Mass() - before;
            char nums[96]; std::snprintf(nums, sizeof nums, "%.12g, expected %.12g", added, want);
            check(std::abs(added - want) <= 1e-7 * want, what + ": adds " + nums);
            check(wallFaces(b) == 0, what + ": the wall is gone, faces left " + std::to_string(wallFaces(b)));
        }
    }
    { // a curved edge: the rim of a cylinder, the hand-built circle against the kernel's
        auto rim = [](Feature fl) {
            Part p;
            prim(p, "cylinder1", Shape::Cylinder, Op::Base, 0, 0, 0, 1, 2);
            fl.edges = {{face(p, "cylinder1", "top"), face(p, "cylinder1", "wall")}};
            p.features.push_back(fl);
            Build b = rebuild(p);
            if (!b.ok) { check(false, "a fillet on a cylinder's rim builds: " + b.error); return -1.0; }
            GProp_GProps g;
            BRepGProp::VolumeProperties(b.shape, g);
            return 3.14159265358979323846 * 2 - g.Mass();
        };
        const double kernel = rim(f);
        Feature hc = f; hc.asymmetric = true; hc.radius2 = 0.2;
        near(rim(hc), kernel, 0.01, "the hand-built circle round a cylinder's rim, as the kernel's");
        Feature hr = f; hr.profile = 1; hr.rho = 0.5;
        check(rim(hr) > 0 && rim(hr) < kernel, "a parabola round the rim takes less than the circle");
    }
    { // on a surface: an L of two flat faces 2 and 1 wide, 3 long; a parabola between them trims 0.5 off each flat
        Part p;
        Sketch s; s.id = "sketch1"; s.plane = 0;
        const int a = skAddLine(s, skAddPoint(s, 0, 0), skAddPoint(s, 2, 0));
        const int b = skAddLine(s, s.entities.back().p1, skAddPoint(s, 2, 1));
        p.sketches = {s};
        Feature e; e.id = "extrude1"; e.kind = Kind::Extrude; e.op = Op::NewBody; e.sketch = "sketch1"; e.c = 3; e.surface = true;
        p.features = {e};
        Feature sf = blend("fillet1", Kind::Fillet, 0.5, {{"extrude1/side/e" + std::to_string(a), "extrude1/side/e" + std::to_string(b)}});
        sf.profile = 1; sf.rho = 0.5;
        p.features.push_back(sf);
        Build bd = rebuild(p);
        double flats = 0, round = 0;
        for (const FaceRec& rec : bd.faces) { GProp_GProps g; BRepGProp::SurfaceProperties(rec.face, g); (rec.feature == "fillet1" ? round : flats) += g.Mass(); }
        if (std::getenv("ANVIL_BLENDDEBUG")) {
            for (const FaceRec& rec : bd.faces) { GProp_GProps g; BRepGProp::SurfaceProperties(rec.face, g); std::printf("  face %s (%s) area %g\n", rec.root.c_str(), rec.feature.c_str(), g.Mass()); }
            for (const Issue& i : bd.issues) std::printf("  issue %s\n", i.msg.c_str());
        }
        check(bd.ok && round > 0, "a parabola round on a surface builds and has its face: " + bd.error);
        near(flats, 6, 0.01, "the surface's flats, trimmed back 0.5 each (area)");
        for (const Issue& i : bd.issues) check(i.msg.find("left out") == std::string::npos, "nothing left out on the surface: " + i.msg);
        int shells = 0;
        for (TopExp_Explorer x(bd.shape, TopAbs_SHELL); x.More(); x.Next()) ++shells;
        check(shells == 1, "the round is sewn to the flats in one sheet, shells " + std::to_string(shells));
    }
    c.blendType = 0; c.partialStart = 25; c.partialEnd = 25;
    near(removed(c, 2, 2, 2, "partial chamfer"), 0.5 * 0.04 * L / 2, 0.01, "chamfer on the middle half of the edge");
}
// Sizes that vary along a chain and blends on part of one, against the volumes worked out by hand. A round of radius r leaves
// (1 - pi/4) r^2 of a square corner; turned about an axis R away from that corner, (1 - pi/4) r^2 R - (5/6 - pi/4) r^3 per radian.
static void varyingAndPartialBlends() {
    std::puts("[G] Fillets that vary and blends on part of an edge");
    const double pi = 3.14159265358979323846, A = 1 - pi / 4, M = 5.0 / 6 - pi / 4;
    auto two = [](double a, double b) { return (a * a + a * b + b * b) / 3; };                         // the mean of r^2, r going evenly from a to b
    auto three = [](double a, double b) { return (a * a * a + a * a * b + a * b * b + b * b * b) / 4; }; // of r^3
    auto takes = [&](const Part& p, const std::string& what, double want, int flats = 0) {
        Part plain = p;
        plain.features.pop_back();
        const Build b0 = rebuild(plain), b = rebuild(p);
        check(b0.ok && b.ok && b.issues.empty(), what + ": builds, no warning: " + b0.error + b.error + (b.issues.empty() ? "" : b.issues[0].msg));
        if (!b0.ok || !b.ok) return;
        GProp_GProps g0, g;
        BRepGProp::VolumeProperties(b0.shape, g0, 1e-12);
        BRepGProp::VolumeProperties(b.shape, g, 1e-12);
        char nums[96]; std::snprintf(nums, sizeof nums, "%.12g, expected %.12g", g0.Mass() - g.Mass(), want);
        check(std::abs(g0.Mass() - g.Mass() - want) <= 1e-7, what + ": takes away " + nums);
        int ends = 0;
        for (const FaceRec& r : b.faces) ends += r.root.find("/end1") != std::string::npos || r.root.find("/end2") != std::string::npos;
        check(ends == flats, what + ": stops on " + std::to_string(flats) + " flat faces, got " + std::to_string(ends));
        const Out o = make(p);
        check(o.m.ok && o.c.closed() && o.c.nonManifoldEdges == 0 && o.c.flippedEdges == 0, what + ": the mesh is closed");
    };
    auto block = [&](Feature f) { Part p; prim(p, "cube1", Shape::Block, Op::Base, 0, 0, 0, 2, 2, 2); f.edges = {{face(p, "cube1", "top"), face(p, "cube1", "front")}}; p.features.push_back(f); return p; };
    auto rim = [&](Feature f) { Part p; prim(p, "cylinder1", Shape::Cylinder, Op::Base, 0, 0, 0, 1, 2); f.edges = {{face(p, "cylinder1", "top"), face(p, "cylinder1", "wall")}}; p.features.push_back(f); return p; };
    auto varies = [](double a, double b, bool straight) { Feature f = blend("fillet1", Kind::Fillet, a, {}); f.blendType = 1; f.radius2 = b; f.straightTransition = straight; return f; };
    auto part = [](Kind k, double r, double from, double to) { Feature f = blend(k == Kind::Fillet ? "fillet1" : "chamfer1", k, r, {}); f.partialStart = from; f.partialEnd = to; return f; };
    takes(block(varies(0.1, 0.3, true)), "a fillet growing evenly", A * 2 * two(0.1, 0.3));
    takes(block(varies(0.1, 0.3, false)), "a fillet growing smoothly", A * 2 * (0.01 + 0.1 * 0.2 + 0.04 * 13 / 35));
    { Feature f = varies(0.1, 0.3, true); f.varPoints.push_back({30, 0.25}); takes(block(f), "a fillet with a size in between", A * 2 * (0.3 * two(0.1, 0.25) + 0.7 * two(0.25, 0.3))); }
    { Feature f = varies(0.1, 0.3, true); f.partialStart = 25; f.partialEnd = 25; takes(block(f), "the middle half of a fillet that grows", A * two(0.15, 0.25), 2); }
    { Feature f = varies(0.1, 0.1, true); f.varPoints.push_back({50, 0.3}); takes(rim(f), "a rim's fillet that grows and shrinks", 2 * pi * (A * two(0.1, 0.3) - M * three(0.1, 0.3))); }
    takes(block(part(Kind::Chamfer, 0.2, 25, 25)), "a chamfer on the middle half", 0.02, 2);
    takes(block(part(Kind::Fillet, 0.2, 25, 0)), "a fillet on all but the first quarter", A * 0.04 * 1.5, 1);
    takes(rim(part(Kind::Fillet, 0.2, 25, 25)), "a fillet on half a rim", pi * (A * 0.04 - M * 0.008), 2);
    takes(rim(part(Kind::Chamfer, 0.2, 10, 0)), "a chamfer on nine tenths of a rim", 0.9 * 2 * pi * (0.02 - 0.008 / 6), 2);
    takes(rim(part(Kind::Chamfer, 0.2, 0, 10)), "a chamfer on nine tenths of a rim, from its other side", 0.9 * 2 * pi * (0.02 - 0.008 / 6), 2);
    { // up a hollow corner it fills
        Part p;
        prim(p, "cube1", Shape::Block, Op::Base, 0, 0, 0, 2, 2, 1);
        prim(p, "cube2", Shape::Block, Op::Union, 0.5, 0, 1, 1, 2, 1);
        Feature f = part(Kind::Fillet, 0.2, 25, 25);
        f.edges = {{face(p, "cube1", "top"), face(p, "cube2", "left")}};
        p.features.push_back(f);
        takes(p, "the middle half of a hollow corner", -A * 0.04, 2);
        Feature v = varies(0.1, 0.3, true);
        v.edges = f.edges;
        p.features.back() = v;
        takes(p, "a hollow corner's fillet that grows", -A * 2 * two(0.1, 0.3));
    }
    { // a straight edge, a quarter turn 0.5 round and another straight edge are one chain: the size grows along all of it
        Part p;
        prim(p, "cube1", Shape::Block, Op::Base, 0, 0, 0, 2, 2, 2);
        p.features.push_back(blend("fillet0", Kind::Fillet, 0.5, {{face(p, "cube1", "front"), face(p, "cube1", "right")}}));
        const double turn = 0.5 * pi / 2, L = 3 + turn;
        for (const bool grows : {true, false}) {
            Feature f = grows ? varies(0.1, 0.2, true) : part(Kind::Fillet, 0.2, 25, 25);
            f.edges = {{face(p, "cube1", "top"), face(p, "cube1", "front")}};
            p.features.push_back(f);
            const double a = 0.1 + 0.1 * 1.5 / L, b = 0.1 + 0.1 * (1.5 + turn) / L;
            if (grows) takes(p, "a fillet growing round a bend", A * 1.5 * (two(0.1, a) + two(b, 0.2)) + pi / 2 * (0.5 * A * two(a, b) - M * three(a, b)));
            else takes(p, "the middle half of a chain round a bend", A * 0.04 * (L / 2 - turn) + pi / 2 * (0.5 * A * 0.04 - M * 0.008), 2);
            p.features.pop_back();
        }
    }
    const Build no = rebuild(rim(varies(0.1, 0.3, true)));
    check(!no.ok || !no.issues.empty(), "a rim's fillet that ends larger than it starts is refused");
}static void filletCircleInMeters() {
    std::puts("[G] Fillet on a circle, part in meters");
    Part p;
    std::string err;
    check(loadProject("tests/parts/fillet_circle_in_meters.anv", p, &err), "the part loads: " + err);
    Build b = rebuild(p);
    check(b.ok, "the part builds: " + b.error);
    if (!b.ok) return;
    int pieces = 0;
    double tol = 0;
    for (const FaceRec& r : b.faces) {
        if (r.root.rfind("fillet1/", 0) != 0) continue;
        ++pieces;
        for (TopExp_Explorer v(r.face, TopAbs_VERTEX); v.More(); v.Next()) tol = std::max(tol, BRep_Tool::Tolerance(TopoDS::Vertex(v.Current())));
    }
    check(pieces == 1, "the fillet around the hub is one face, got " + std::to_string(pieces));
    check(tol < 1e-5, "its corners are tight, worst tolerance " + std::to_string(tol / p.scale) + " mm");
}

// The user's Tripod, its counterbore fillet given 12 sides like its hole. A blend with its own count kept its own
// division on each of the 3 pieces the kernel cut it into, so its lines missed the hole's. Then the leg's round end
// beyond it, round another axis, pulled its columns onto its own lines, askew until the fillet folded. Now the fillet
// is one ring of quads on its hole's 12 lines, on every leg.
// A pattern repeats the hole and fillet on the other legs. The kernel reports only 2 of each fillet's 3 pieces as made
// from its edge, so the third is named <id>/newN. Numbered in the kernel's order, a copy's was new3 with the copies
// added in one boolean and new2 with them added one by one; now it's numbered by position, the same both ways.
static void filletSetSidesRoundHole() {
    std::puts("[G] Fillet given its own count round a hole");
    Part p;
    std::string err;
    check(loadProject("tests/parts/tripod_fillet_set_sides.anv", p, &err), "the part loads: " + err);
    Out o = make(p);
    healthy(o, "tripod with a 12-sided fillet");
    check(o.c.flippedEdges == 0, "the fillet doesn't fold, flipped edges " + std::to_string(o.c.flippedEdges));
    for (const std::string copy : {"", "circularpattern7/1/", "circularpattern7/2/"}) {
        // Its last row has a pentagon where a line of the leg's walls, or the real corner where its side meets its round
        // end, meets the rim (the user's second reference); this checked quads only until then.
        int fq = 0, f5 = 0, fo = 0, q, ng, t;
        for (const Poly& poly : o.m.polys) if (o.m.faces[poly.face].root.rfind(copy + "fillet16/", 0) == 0) (poly.n == 4 ? fq : poly.n == 5 ? f5 : fo)++;
        const std::string leg = copy.empty() ? "the first leg" : copy;
        check(fq > 0 && (fq + f5) % 12 == 0 && f5 <= 12 && fo == 0, leg + ": the fillet is rings of the hole's 12 columns, quads and a few pentagons, got " + std::to_string(fq) + " quads + " +
              std::to_string(f5) + " pentagons + " + std::to_string(fo) + " others");
        polyCount(o, copy + "extrude7/side/e5", q, ng, t);
        check(q == 12 && ng == 0 && t == 0, leg + ": the hole is 12 quads, got " + std::to_string(q) + " + " + std::to_string(ng) + " + " + std::to_string(t));
    }
    g_patternsOneByOne = true;
    const Build single = rebuild(p);
    g_patternsOneByOne = false;
    auto fresh = [](const Build& b) { std::vector<std::string> r; for (const FaceRec& f : b.faces) if (f.root.find("fillet16/") != std::string::npos) r.push_back(f.root); std::sort(r.begin(), r.end()); return r; };
    const std::vector<std::string> a = fresh(o.b), c = fresh(single);
    check(a.size() == 9 && a == c, "the fillets' faces, three each, get the same names either way, " + std::to_string(a.size()) + " / " + std::to_string(c.size()) +
                                       (a.empty() || c.empty() ? std::string() : ", first " + a[0] + " / " + c[0]));
}

// The user's Tripod as they edited its mesh by hand into what they want (Quad_FBX_Ref.blend, 20 November 2026). Each
// adjustment becomes a check here as the mesher learns it.
static void quadReferenceTripod() {
    std::puts("[G] The user's Tripod reference");
    Part p;
    std::string err;
    check(loadProject("tests/parts/tripod_quad_ref.anv", p, &err), "the part loads: " + err);
    Out o = make(p);
    healthy(o, "the Tripod reference");
    int q, ng, t;
    // Flat rings between two circles round one centre are rings of quads: each counterbore's floor, 12 like its hole,
    // and the flat between the chamfered hole and the dome, 15 like both.
    for (const std::string copy : {"", "circularpattern7/1/", "circularpattern7/2/"}) {
        polyCount(o, copy + "extrude7/start", q, ng, t);
        check(q == 12 && ng == 0 && t == 0, "Tripod reference: the counterbore floor " + copy + "extrude7/start is 12 quads, got " + std::to_string(q) + " + " + std::to_string(ng) + " + " + std::to_string(t));
    }
    polyCount(o, "extrude1/end", q, ng, t);
    check(q == 15 && ng == 0 && t == 0, "Tripod reference: the flat ring round the top's chamfer is 15 quads, got " + std::to_string(q) + " + " + std::to_string(ng) + " + " + std::to_string(t));
    // Each wall of the hex nut pockets is one polygon, with no point but its corners and where a line meets it: the edges
    // along the leg's round end bend too little to need a midpoint, and five points stay one polygon, not strips.
    for (const std::string copy : {"", "circularpattern7/1/", "circularpattern7/2/"})
        for (int e : {19, 20, 22, 24, 26, 28}) {
            const std::string wall = copy + "extrude5/side/e" + std::to_string(e);
            polyCount(o, wall, q, ng, t);
            const int want = e == 19 || e == 28 ? 4 : 5;
            int corners = 0;
            for (const Poly& poly : o.m.polys) if (o.m.faces[poly.face].root == wall) corners = poly.n;
            check(q + ng == 1 && t == 0 && corners == want, "Tripod reference: the hex pocket wall " + wall + " is one " + std::to_string(want) + "-sided polygon, got " +
                  std::to_string(q) + " + " + std::to_string(ng) + " + " + std::to_string(t) + ", " + std::to_string(corners) + " corners");
        }
    // Polygon sizes on a face, as "4x2 5x1" (count of each size), to compare with the reference's.
    auto sizes = [&](const std::string& root) {
        std::map<int, int> n;
        for (const Poly& poly : o.m.polys) if (o.m.faces[poly.face].root == root) n[poly.n]++;
        std::string s;
        for (const auto& [k, c] : n) s += (s.empty() ? "" : " ") + std::to_string(k) + "x" + std::to_string(c);
        return s;
    };
    auto same = [&](const std::string& root, const std::string& want, const std::string& what) {
        const std::string got = sizes(root);
        check(got == want, "Tripod reference: " + what + " (" + root + ") is " + want + ", got " + got);
    };
    // Symmetry lines: the bottom, cut with one round hole, is cut along its three mirror axes into six; the hole gets a
    // point where a gap's axis meets it between two of its own; the line along each leg runs up its slot's end wall (a
    // row of that arc wall), and the line along each gap up the arc wall between the legs (an even count there).
    same("extrude1/start", "13x6", "the bottom, in six along the legs and gaps");
    same("extrude8/side/e5", "4x12 5x3", "the central hole, a point where each gap's line meets it");
    for (const std::string copy : {"", "circularpattern7/1/", "circularpattern7/2/"}) same(copy + "extrude4/side/e2", "4x6", "each slot's end wall, split down its middle");
    // The bolt's height runs round the leg walls and the hub as an edge loop, through the counterbore's and the hex
    // pocket's side corners; the arc between the legs has it and its middle line.
    same("extrude1/side/e25", "4x12", "the arcs between the legs, their middle line and the bolt's height");
    same("extrude1/side/e51", "4x1 5x1 6x1 8x1", "the leg's side by the counterbore");
    same("extrude1/side/e75", "4x1 5x2 7x1", "the leg's side by the hex pocket");
    // The counterbore fillet's rim keeps the round end's column where it lands and the real corner where the leg's side
    // meets the round end: the round end has the lines up and down from the rim, the fillet's last row pentagons there.
    same("extrude1/side/e16", "4x4 5x2 6x4 7x2", "the leg's round end round the counterbore");
    int fq = 0, f5 = 0, fo = 0;
    for (const Poly& poly : o.m.polys) if (o.m.faces[poly.face].root.rfind("fillet16/", 0) == 0) (poly.n == 4 ? fq : poly.n == 5 ? f5 : fo)++;
    check(fq + f5 == 36 && f5 == 4 && fo == 0, "Tripod reference: the counterbore fillet is 12 columns by 3 rows, 4 of them pentagons where lines meet its rim, got " +
          std::to_string(fq) + " quads, " + std::to_string(f5) + " pentagons, " + std::to_string(fo) + " others");
}

// A thin cut thicker than its arcs' radius (57.2 on a 39 wide outline, half each way): the strips along the arcs folded
// past the arcs' center and were dropped, which left a fin standing in the middle of the pocket. Now each arc is a fan
// and a disk around its center. A ray down through that center must meet the pocket's floor, not the fin's top.
static void thinFoldedArc() {
    std::puts("[G] Thin wall thicker than its arcs");
    Part p;
    std::string err;
    check(loadProject("tests/parts/thin_folded_arc.anv", p, &err), "the part loads: " + err);
    Build b = rebuild(p);
    check(b.ok, "the thin cut builds: " + b.error);
    if (!b.ok) return;
    const Sketch* s = findSketch(b.resolved, "sketch3");
    check(s != nullptr, "it has the thin cut's sketch");
    if (!s) return;
    b.before = b.shape; // faceAlongRay looks at `before`
    b.beforeFaces = b.faces;
    std::string first;
    for (double side : {1.0, -1.0}) {
        double o[3], n[3];
        sketchToWorld(*s, 0.03, 89.99, b.resolved.scale, o, 0);
        sketchToWorld(*s, 0.03, 89.99, b.resolved.scale, n, side);
        const double d[3] = {n[0] - o[0], n[1] - o[1], n[2] - o[2]};
        if (const FaceRec* r = faceAlongRay(b, o, d)) { first = r->root; break; }
    }
    check(first.rfind("extrude2/", 0) == 0, "a ray through the arcs' center meets the pocket, not a fin: met " + first);
    // The two arcs meet smoothly at the bottom: the pocket's wall is one circle of radius 19.56 + 28.6 around their
    // center, with no corner piece at the join. Ends offset along a chord's normal left a bump and waves there.
    double c0[3], c1[3];
    sketchToWorld(*s, 0.029230754866565262, 89.98650573915657, b.resolved.scale, c0, 0);
    sketchToWorld(*s, 0.029230754866565262, 89.98650573915657, b.resolved.scale, c1, 1);
    const gp_Vec axis = gp_Vec(c1[0] - c0[0], c1[1] - c0[1], c1[2] - c0[2]).Normalized();
    const double want = (19.563377647316202 + 28.600000000000062) * b.resolved.scale;
    double worst = 0;
    int walls = 0;
    for (const FaceRec& r : b.faces) {
        if (r.root.rfind("extrude2/", 0) != 0) continue;
        check(r.root.find("/ext") == std::string::npos && r.root.find("/join") == std::string::npos, "no corner piece where the arcs meet smoothly: " + r.root);
        if (r.root != "extrude2/side/e43/thin" && r.root != "extrude2/side/e57/thin") continue;
        ++walls;
        BRepAdaptor_Surface su(r.face);
        for (int i = 0; i <= 20; ++i)
            for (int j = 0; j <= 4; ++j) {
                const gp_Pnt q = su.Value(su.FirstUParameter() + (su.LastUParameter() - su.FirstUParameter()) * i / 20,
                                          su.FirstVParameter() + (su.LastVParameter() - su.FirstVParameter()) * j / 4);
                const gp_Vec w(q.X() - c0[0], q.Y() - c0[1], q.Z() - c0[2]);
                worst = std::max(worst, std::abs((w - axis * w.Dot(axis)).Magnitude() - want) / want);
            }
    }
    check(walls >= 2, "the pocket has both arcs' walls");
    check(worst < 1e-3, "the pocket's wall is a clean circle: off by " + std::to_string(worst * 100) + "%");
}

// A whole-part mirror fused its copy into the cut of extrude1, so while editing the mirror the cut's faces weren't
// there to click. The build keeps the part from before the mirror (keepBefore), with the cut, to pick from.
static void mirrorFillsCut() {
    std::puts("[G] Picking under a mirror's preview");
    Part p;
    std::string err;
    check(loadProject("tests/parts/mirror_fills_cut.anv", p, &err), "the part loads: " + err);
    p.rollback = 3; // through mirror2, as while editing it
    p.keepBefore = "mirror2";
    auto cutFaces = [](const std::vector<FaceRec>& faces) { int n = 0; for (const FaceRec& r : faces) if (r.feature == "extrude1" && r.root.rfind("extrude1/", 0) == 0) ++n; return n; };
    RebuildCache cache;
    for (int pass = 0; pass < 2; ++pass) { // the second from the cache
        Build b = rebuild(p, &cache);
        check(b.ok, "the mirror builds: " + b.error);
        check(!b.before.IsNull() && cutFaces(b.beforeFaces) > 0, "the part before the mirror keeps the cut's faces, pass " + std::to_string(pass));
        // The ray from far above the cut's first face, down through its middle, meets a face of the kept part.
        for (const FaceRec& r : b.beforeFaces) {
            if (r.root.rfind("extrude1/", 0) != 0) continue;
            Bnd_Box box; BRepBndLib::Add(r.face, box);
            double x0, y0, z0, x1, y1, z1; box.Get(x0, y0, z0, x1, y1, z1);
            const double o[3] = {(x0 + x1) / 2, (y0 + y1) / 2, z1 + 10}, d[3] = {0, 0, -1};
            check(faceAlongRay(b, o, d) != nullptr, "a ray down onto the cut meets the part before the mirror");
            break;
        }
    }
}

// A curve started on the origin used the origin's reference point as its own end, so every rebuild pulled that end
// back to the origin, and nothing visible held it there. Loading gives it its own point, joined by a Coincident.
static void curveOnOriginRef() {
    std::puts("[G] Curve drawn from the origin");
    Part p;
    std::string err;
    check(loadProject("tests/parts/curve_on_origin_ref.anv", p, &err), "the part loads: " + err);
    Sketch* s = nullptr;
    for (Sketch& k : p.sketches) if (k.id == "sketch3") s = &k;
    check(s != nullptr, "it has the path sketch");
    if (!s) return;
    const SkEntity* curve = findEntity(*s, 8);
    check(curve != nullptr, "it has the curve");
    if (!curve) return;
    const int end = curve->p0;
    check(!skIsRef(*s, end), "the curve's end is its own point, not the reference's");
    int link = 0;
    for (const SkConstraint& c : s->constraints) if (c.type == ConType::Coincident && (c.a == end || c.b == end) && skIsRef(*s, c.a == end ? c.b : c.a)) link = c.id;
    check(link != 0, "a Coincident joins it to the origin, where it shows");
    skDeleteConstraint(*s, link);
    skRemoveUnusedRefs(*s, {});
    const SkPoint* before = findPoint(*s, end);
    const double x = before->x, y = before->y;
    Out o = make(p);
    const Sketch* built = nullptr;
    for (const Sketch& k : o.b.resolved.sketches) if (k.id == "sketch3") built = &k;
    const SkPoint* after = built ? findPoint(*built, end) : nullptr;
    check(after && std::hypot(after->x - x, after->y - y) < 1e-9, "with the Coincident deleted, a rebuild leaves the end where it is");
}

// A thin wall on BÃƒÂ©zier segments meeting at sharp corners was rejected: inside each corner the two offsets overlapped,
// and the line joining them made the outline cross itself. Inside, they now stop where they cross; outside, the corner
// is extended, cut straight, or rounded. Walls too thick for a bend are built in strips and merged.
static void thinSplineCorners() {
    std::puts("[G] Thin wall on curves with sharp corners");
    Part p;
    std::string err;
    check(loadProject("tests/parts/thin_spline_corners.anv", p, &err), "the part loads: " + err);
    Feature* f = nullptr;
    for (Feature& k : p.features) if (k.id == "extrude5") f = &k;
    check(f && f->thin, "it has the thin wall");
    if (!f) return;
    const char* cornerName[] = {"extended", "straight", "rounded"};
    for (int corner = 0; corner < 3; ++corner)
        for (int side = 0; side < 3; ++side) {
            f->thinCorner = corner; f->thinSide = side; f->thickness = 2;
            const Out o = make(p);
            const std::string what = std::string(cornerName[corner]) + " corners, side " + std::to_string(side);
            check(o.b.ok, what + ": it builds: " + o.b.error);
            if (!o.b.ok) continue;
            check(o.m.ok && o.c.closed(), what + ": its mesh is closed");
            const std::string mark = corner == 0 ? "/ext" : corner == 1 ? "/join" : "/round";
            bool found = false;
            for (const auto& k : o.m.faces) if (k.root.rfind("extrude5/", 0) == 0 && k.root.find(mark) != std::string::npos) found = true;
            // Side 0's only outside corner is e9 to e13, which meet smoothly (to 1.4e-5): no corner piece there. The
            // old chord normals made one, a bump on the wall.
            if (side == 0) check(!found, what + ": no corner piece where the curves meet smoothly");
            else check(found, what + ": the outside corners are named " + mark);
        }
    // Far too thick for the bends: the wall folds over itself, and is merged into one solid.
    f->thinCorner = 0; f->thinSide = 0; f->thickness = 25;
    const Out o = make(p);
    check(o.b.ok, "a wall folding over itself is merged: " + o.b.error);
    check(o.b.ok && o.m.ok && o.c.closed(), "the merged wall's mesh is closed");
    Part again;
    f->thinCorner = 2;
    check(parseProject(serializeProject(p), again, &err) && findFeature(again, "extrude5")->thinCorner == 2, "the corner choice survives saving: " + err);
}

// Up to next: each region of the profile stops at the first surface it meets, here two steps at different heights.
// Symmetric: two points or two lines about a line, which can be a plane's line through the sketch.
static void symmetricTests() {
    auto mirrored = [](const Sketch& s, int p, int q, double ox, double oy, double dx, double dy) {
        const SkPoint* a = findPoint(s, p); const SkPoint* b = findPoint(s, q);
        const double len = std::hypot(dx, dy); dx /= len; dy /= len;
        const double t = (a->x - ox) * dx + (a->y - oy) * dy, fx = ox + dx * t, fy = oy + dy * t;
        return std::hypot(2 * fx - a->x - b->x, 2 * fy - a->y - b->y) < 1e-6;
    };
    {
        // Two points about a slanted line, which isn't construction.
        Sketch s; s.id = "sketch1";
        const int o = skAddPoint(s, 0, 0), e = skAddPoint(s, 2, 1);
        const int axis = skAddLine(s, o, e);
        skAddConstraint(s, ConType::Fix, o, 0, 0, 0);
        skAddConstraint(s, ConType::Fix, e, 0, 2, 1);
        const int p = skAddPoint(s, 1, 3), q = skAddPoint(s, 3, -2);
        skAddConstraint(s, ConType::Fix, p, 0, 1, 3);
        check(skAddSymmetric(s, p, q, axis) != 0, "symmetric: two points and a line are accepted");
        check(solveSketch(s).ok && mirrored(s, p, q, 0, 0, 2, 1), "symmetric: the free point lands on the fixed one's mirror image");
        check(skAddSymmetric(s, p, q, p) == 0, "symmetric: a point can't be the axis");
    }
    {
        // Two lines about a construction line, picked with their ends crossed over: the pairing follows how they lie.
        Sketch s; s.id = "sketch1";
        const int o = skAddPoint(s, 0, -5), e = skAddPoint(s, 0, 5);
        const int axis = skAddLine(s, o, e);
        for (SkEntity& k : s.entities) k.construction = true;
        skAddConstraint(s, ConType::Fix, o, 0, 0, -5);
        skAddConstraint(s, ConType::Fix, e, 0, 0, 5);
        const int a0 = skAddPoint(s, 1, 0), a1 = skAddPoint(s, 3, 2);
        const int left = skAddLine(s, a0, a1);
        skAddConstraint(s, ConType::Fix, a0, 0, 1, 0);
        skAddConstraint(s, ConType::Fix, a1, 0, 3, 2);
        const int b0 = skAddPoint(s, -2.8, 2.3), b1 = skAddPoint(s, -1.2, 0.1); // drawn from the far end back
        const int right = skAddLine(s, b0, b1);
        const int id = skAddSymmetric(s, left, right, axis);
        check(id != 0, "symmetric: two lines and a line are accepted");
        check(solveSketch(s).ok && mirrored(s, a0, b1, 0, -5, 0, 1) && mirrored(s, a1, b0, 0, -5, 0, 1), "symmetric: each line's ends mirror the other's, nearest to nearest");
        Part p; p.sketches = {s};
        Part back;
        std::string err;
        check(parseProject(serializeProject(p), back, &err) && back.sketches[0].constraints.back().axis == axis && back.sketches[0].constraints.back().type == ConType::Symmetric, "symmetric: its axis survives saving: " + err);
        skDeleteEntity(s, axis);
        bool gone = true;
        for (const SkConstraint& c : s.constraints) if (c.id == id) gone = false;
        check(gone, "symmetric: deleting the axis deletes the relation");
    }
    {
        // One relation per axis: pairs added about the same line join it, and leave it one by one.
        Sketch s; s.id = "sketch1";
        const int o = skAddPoint(s, 0, -5), e = skAddPoint(s, 0, 5);
        const int axis = skAddLine(s, o, e);
        skAddConstraint(s, ConType::Fix, o, 0, 0, -5);
        skAddConstraint(s, ConType::Fix, e, 0, 0, 5);
        const int p1 = skAddPoint(s, 1, 1), q1 = skAddPoint(s, -2, 1.5), p2 = skAddPoint(s, 3, -1), q2 = skAddPoint(s, -3.5, -1);
        skAddConstraint(s, ConType::Fix, p1, 0, 1, 1);
        skAddConstraint(s, ConType::Fix, p2, 0, 3, -1);
        const int id1 = skAddSymmetric(s, p1, q1, axis), id2 = skAddSymmetric(s, p2, q2, axis);
        const SkConstraint* rel = nullptr;
        int relations = 0;
        for (const SkConstraint& c : s.constraints) if (c.type == ConType::Symmetric) { ++relations; rel = &c; }
        check(id1 && id1 == id2 && relations == 1 && rel->pairs.size() == 2, "symmetric group: two pairs about one axis make one relation");
        check(skAddSymmetric(s, q1, p1, axis) == id1 && rel->pairs.size() == 2, "symmetric group: a pair already in it isn't added twice");
        check(solveSketch(s).ok && mirrored(s, p1, q1, 0, -5, 0, 1) && mirrored(s, p2, q2, 0, -5, 0, 1), "symmetric group: both pairs mirror");
        Part part; part.sketches = {s};
        Part back;
        std::string err;
        const bool read = parseProject(serializeProject(part), back, &err);
        size_t pairs = 0;
        if (read) for (const SkConstraint& c : back.sketches[0].constraints) if (c.type == ConType::Symmetric) pairs = c.pairs.size();
        check(read && pairs == 2, "symmetric group: its pairs survive saving: " + err);
        skDeleteEntity(s, q1); // a point goes: only its pair leaves the relation
        relations = 0; pairs = 0;
        for (const SkConstraint& c : s.constraints) if (c.type == ConType::Symmetric) { ++relations; pairs = c.pairs.size(); }
        check(relations == 1 && pairs == 1, "symmetric group: deleting one member takes only its pair out");
        skDeleteEntity(s, q2);
        relations = 0;
        for (const SkConstraint& c : s.constraints) if (c.type == ConType::Symmetric) ++relations;
        check(relations == 0, "symmetric group: the relation goes with its last pair");
    }
    {
        // Older files: one Symmetric per pair, in a and b, become one relation per axis.
        Sketch s; s.id = "sketch1";
        const int o = skAddPoint(s, 0, -5), e = skAddPoint(s, 0, 5);
        const int axis = skAddLine(s, o, e);
        const int p1 = skAddPoint(s, 1, 1), q1 = skAddPoint(s, -1, 1), p2 = skAddPoint(s, 2, 0), q2 = skAddPoint(s, -2, 0);
        for (auto [a, b] : {std::pair{p1, q1}, std::pair{p2, q2}}) {
            SkConstraint c; c.id = s.nextId++; c.type = ConType::Symmetric; c.a = a; c.b = b; c.axis = axis;
            s.constraints.push_back(c);
        }
        skUpgradeSketch(s);
        int relations = 0; size_t pairs = 0;
        for (const SkConstraint& c : s.constraints) if (c.type == ConType::Symmetric) { ++relations; pairs = c.pairs.size(); }
        check(relations == 1 && pairs == 2, "symmetric upgrade: an older file's pairs merge into one relation");
    }
    {
        // Mirrored circles: one pair holds the center and the size, no Equal needed.
        Sketch s; s.id = "sketch1";
        const int o = skAddPoint(s, 0, -5), e = skAddPoint(s, 0, 5);
        const int axis = skAddLine(s, o, e);
        skAddConstraint(s, ConType::Fix, o, 0, 0, -5);
        skAddConstraint(s, ConType::Fix, e, 0, 0, 5);
        const int c = skAddPoint(s, 3, 1);
        const int circle = skAddCircle(s, c, 1);
        skAddConstraint(s, ConType::Fix, c, 0, 3, 1);
        std::string why;
        const std::vector<int> made = skMirror(s, {circle}, axis, &why);
        bool equal = false;
        for (const SkConstraint& k : s.constraints) if (k.type == ConType::Equal) equal = true;
        check(made.size() == 1 && !equal, "symmetric circle: mirrored without an Equal: " + why);
        skAddConstraint(s, ConType::Radius, circle, 0, 1.5);
        const SkEntity* image = made.empty() ? nullptr : findEntity(s, made[0]);
        check(solveSketch(s).ok && image && std::abs(image->r - 1.5) < 1e-6 && std::abs(findPoint(s, image->p0)->x + 3) < 1e-6, "symmetric circle: its image follows the radius");
    }
    {
        // Fix X, Fix Y: each holds one axis only.
        Sketch s; s.id = "sketch1";
        const int p = skAddPoint(s, 1, 2), q = skAddPoint(s, 4, 5);
        skAddConstraint(s, ConType::FixX, p, 0, 1, 2);
        skAddConstraint(s, ConType::FixY, q, 0, 4, 5);
        skAddConstraint(s, ConType::Distance, p, q, 10);
        const SolveResult r = solveSketch(s);
        const SkPoint* a = findPoint(s, p); const SkPoint* b = findPoint(s, q);
        check(r.ok && std::abs(a->x - 1) < 1e-9 && std::abs(b->y - 5) < 1e-9 && std::abs(std::hypot(b->x - a->x, b->y - a->y) - 10) < 1e-6, "fix x/y: each keeps its own axis while the other moves");
        Part part; part.sketches = {s};
        Part back;
        std::string err;
        check(parseProject(serializeProject(part), back, &err) && back.sketches[0].constraints.size() == 3 && back.sketches[0].constraints[0].type == ConType::FixX && back.sketches[0].constraints[1].type == ConType::FixY,
              "fix x/y: saved and read back: " + err);
        check(skAddConstraint(s, ConType::FixX, p, 0, 1, 2) != 0, "fix x/y: a second Fix X is its own relation, as Fix is");
    }
    {
        // Equal between any two curves: a line and an arc have one length.
        Sketch s; s.id = "sketch1";
        const int a = skAddPoint(s, 0, 0), b = skAddPoint(s, 3, 0);
        const int line = skAddLine(s, a, b);
        skAddConstraint(s, ConType::Fix, a, 0, 0, 0);
        skAddConstraint(s, ConType::Fix, b, 0, 3, 0);
        const int c = skAddPoint(s, 0, 5), st = skAddPoint(s, 1, 5), en = skAddPoint(s, 0, 6);
        const int arc = skAddArc(s, c, st, en);
        skAddConstraint(s, ConType::Fix, c, 0, 0, 5);
        skAddConstraint(s, ConType::Fix, st, 0, 1, 5);
        skAddConstraint(s, ConType::Equal, line, arc, 0, 1);
        const SolveResult r = solveSketch(s);
        const SkPoint* e = findPoint(s, en);
        double sweep = std::atan2(e->y - 5, e->x) - 0; // from the start at angle 0, counter-clockwise
        if (sweep < 0) sweep += 2 * std::acos(-1.0);
        check(r.ok && std::abs(sweep - 3) < 1e-6, "equal: an arc of radius 1 is as long as a line of 3");
    }
    {
        // About the YZ plane, then a plane feature that moves: the line follows it, and the points with it.
        Sketch s; s.id = "sketch1"; // on XY
        RefPlane moving; moving.id = "plane1";
        const double o[3] = {2, 0, 0}, x[3] = {0, 1, 0}, y[3] = {0, 0, 1};
        for (int k = 0; k < 3; ++k) { moving.origin[k] = o[k]; moving.x[k] = x[k]; moving.y[k] = y[k]; }
        std::vector<RefPlane> planes = {moving};
        const int yz = skAddPlaneRef(s, "2", planes);
        check(yz != 0, "symmetric: the YZ plane crosses an XY sketch");
        check(skAddPlaneRef(s, "0", planes) == 0, "symmetric: the sketch's own plane doesn't cross it");
        const int p = skAddPoint(s, 1.5, 1), q = skAddPoint(s, -4, 2);
        skAddConstraint(s, ConType::Fix, p, 0, 1.5, 1);
        skAddSymmetric(s, p, q, yz);
        check(solveSketch(s).ok && std::abs(findPoint(s, q)->x + 1.5) < 1e-6 && std::abs(findPoint(s, q)->y - 1) < 1e-6, "symmetric: mirrored about the YZ plane");
        const int line = skAddPlaneRef(s, "plane1", planes);
        const int r = skAddPoint(s, 0, 4), t = skAddPoint(s, 7, 4.5);
        skAddConstraint(s, ConType::Fix, r, 0, 0, 4);
        skAddSymmetric(s, r, t, line);
        check(solveSketch(s).ok && std::abs(findPoint(s, t)->x - 4) < 1e-6, "symmetric: mirrored about a plane feature at x 2");
        planes[0].origin[0] = 3;
        check(skUpdateRefs(s, TopoDS_Shape(), {}, 1, nullptr, nullptr, &planes), "symmetric: the plane's line moves with the plane");
        check(solveSketch(s).ok && std::abs(findPoint(s, t)->x - 6) < 1e-6, "symmetric: the mirrored point follows the plane to x 3");
        Sketch side; side.id = "sketch2"; side.plane = 1; // XZ: YZ cuts it along its Y, which is world Z
        const int up = skAddPlaneRef(side, "2", planes);
        const SkEntity* l = findEntity(side, up);
        check(l && std::abs(findPoint(side, l->p0)->x) < 1e-9 && std::abs(findPoint(side, l->p1)->x) < 1e-9, "symmetric: the YZ plane cuts an XZ sketch along u 0");
    }
    {
        // Axes as references: Y lies along an XY sketch's v, Z pierces it at the origin, and an axis feature follows when it moves.
        Sketch s; s.id = "sketch1"; // on XY
        RefAxis moving; moving.id = "axis1";
        const double o[3] = {2, 0, 0}, d[3] = {0, 1, 0};
        for (int k = 0; k < 3; ++k) { moving.origin[k] = o[k]; moving.dir[k] = d[k]; }
        std::vector<RefAxis> axes = {moving};
        const int y = skAddAxisRef(s, "1", axes);
        const SkEntity* l = findEntity(s, y);
        check(l && l->type == SkType::Line && std::abs(findPoint(s, l->p0)->x) < 1e-9 && std::abs(findPoint(s, l->p1)->x) < 1e-9, "axis ref: Y is a line along u 0");
        check(skIsRef(s, y) && skAddAxisRef(s, "1", axes) == y, "axis ref: a reference, made once");
        const int z = skAddAxisRef(s, "2", axes);
        const SkPoint* zp = findPoint(s, z);
        check(zp && std::hypot(zp->x, zp->y) < 1e-9, "axis ref: Z pierces an XY sketch at the origin");
        const int line = skAddAxisRef(s, "axis1", axes);
        const int r = skAddPoint(s, 0, 4), t = skAddPoint(s, 7, 4.5);
        skAddConstraint(s, ConType::Fix, r, 0, 0, 4);
        skAddSymmetric(s, r, t, line);
        check(solveSketch(s).ok && std::abs(findPoint(s, t)->x - 4) < 1e-6, "axis ref: mirrored about an axis feature at x 2");
        axes[0].origin[0] = 3;
        check(skUpdateRefs(s, TopoDS_Shape(), {}, 1, nullptr, nullptr, nullptr, &axes), "axis ref: the line moves with the axis");
        check(solveSketch(s).ok && std::abs(findPoint(s, t)->x - 6) < 1e-6, "axis ref: the mirrored point follows the axis to x 3");
        Part p; p.sketches.push_back(s);
        Part back;
        std::string err;
        check(parseProject(serializeProject(p), back, &err) && back.sketches[0].refs.size() == s.refs.size(), "axis ref: saved and read back: " + err);
    }
    {
        // A diameter about an axis: the point sits half the value from it, and it survives saving.
        Sketch s; s.id = "sketch1";
        const int y = skAddAxisRef(s, "1", {});
        const int p = skAddPoint(s, 3, 1);
        skAddConstraint(s, ConType::Fix, p, 0, 3, 1);
        const int q = skAddPoint(s, 1, 2);
        const int d = skAddConstraint(s, ConType::PointLineDistance, q, y, 10);
        for (SkConstraint& c : s.constraints) if (c.id == d) c.diameter = true;
        check(solveSketch(s).ok && std::abs(std::abs(findPoint(s, q)->x) - 5) < 1e-6, "diameter: Ã˜10 about Y puts the point at x 5");
        Part part; part.sketches.push_back(s);
        Part back;
        std::string err;
        bool kept = false;
        if (parseProject(serializeProject(part), back, &err)) for (const SkConstraint& c : back.sketches[0].constraints) if (c.id == d) kept = c.diameter;
        check(kept, "diameter: saved and read back: " + err);
        for (SkConstraint& c : part.sketches[0].constraints) if (c.id == d) { c.diameter = false; c.radius = true; }
        kept = false;
        if (parseProject(serializeProject(part), back, &err)) for (const SkConstraint& c : back.sketches[0].constraints) if (c.id == d) kept = c.radius && !c.diameter;
        check(kept, "radius about a line: saved and read back: " + err);
    }
}

static void upToNext() {
    std::puts("[G] Extrude up to next");
    auto box = [](Part& p, const std::string& id, Op op, double x, double a, double z, double c) { prim(p, id, Shape::Block, op, x, 0.5, z, a, 4, c); };
    auto extrude = [](Op op, double c) {
        Feature f; f.id = "extrude1"; f.kind = Kind::Extrude; f.op = op; f.sketch = "sketch1"; f.c = c; f.endType = Feature::EndUpToNext; return f;
    };
    {
        // A step overhead: z 2 above x 0..1, z 1 above x 1..2. The 2 by 1 profile at z 0 rises to each.
        Part p; p.sketches = {rectSketch(2, 1)};
        box(p, "box1", Op::Base, 0.5, 1, 2, 1); box(p, "box2", Op::Union, 1.5, 1, 1, 2); p.features.push_back(extrude(Op::Union, 5));
        Out o = make(p);
        healthy(o, "up to next, two steps");
        // Only the extrude's own faces: the boxes' walls carry mesh lines of their own, at any height.
        bool left = false, rightTooHigh = false;
        const std::string ext = p.features.back().id;
        for (size_t t = 0; t < o.m.triFace.size(); ++t) {
            if (o.m.faces[o.m.triFace[t]].feature != ext) continue;
            for (int k = 0; k < 3; ++k) {
                const Vert& v = o.m.verts[o.m.idx[t * 3 + k]];
                if (v.p[1] < -1e-6 || v.p[1] > 1 + 1e-6) continue;
                if (std::abs(v.p[0]) < 1e-6 && std::abs(v.p[2] - 2) < 1e-6) left = true;
                if (std::abs(v.p[0] - 2) < 1e-6 && v.p[2] > 1 + 1e-6 && v.p[2] < 3 - 1e-6) rightTooHigh = true;
            }
        }
        check(left, "up to next: the left half rises to the step at 2");
        check(!rightTooHigh, "up to next: the right half stops at the step at 1");
        bool warned = false;
        for (const Issue& i : o.b.issues) if (i.sev == Issue::Warn) warned = true;
        check(!warned, "up to next: no warning when every region meets something");
        Part again;
        std::string err;
        check(parseProject(serializeProject(p), again, &err) && again.features[2].endType == Feature::EndUpToNext, "up to next survives saving: " + err);
    }
    {
        // Nothing overhead on the right: it warns and uses its depth.
        Part p; p.sketches = {rectSketch(2, 1)};
        box(p, "box1", Op::Base, 0.5, 1, 2, 1); p.features.push_back(extrude(Op::Union, 0.5));
        Out o = make(p);
        healthy(o, "up to next, partly meeting nothing");
        bool warned = false;
        for (const Issue& i : o.b.issues) if (i.sev == Issue::Warn) warned = true;
        check(warned, "up to next: a region meeting nothing warns");
    }
    {
        // A cut from the top of a solid block goes all the way through it.
        Part p; p.sketches = {rectSketch(2, 1)};
        p.sketches[0].offset = 2;
        box(p, "box1", Op::Base, 1, 4, 0, 2); p.features.push_back(extrude(Op::Cut, -1));
        Out o = make(p);
        healthy(o, "up to next cut");
        bool bottom = false;
        for (const Vert& v : o.m.verts) if (std::abs(v.p[0] - 2) < 1e-6 && std::abs(v.p[1] - 1) < 1e-6 && std::abs(v.p[2]) < 1e-6) bottom = true;
        check(bottom, "up to next cut: the hole reaches the bottom");
    }
}

// Selected regions, as SolidWorks' Selected contours: nested and crossing profiles split the sketch into areas, used
// automatically as holes inside, or picked one by one.
static void selectedRegions() {
    std::puts("[G] Selected regions");
    const double pi = 3.14159265358979323846;
    auto part = [](const Sketch& s) {
        Part p;
        p.sketches = {s};
        Feature f; f.id = "extrude1"; f.kind = Kind::Extrude; f.op = Op::Base; f.sketch = s.id; f.c = 1;
        p.features.push_back(f);
        return p;
    };
    auto near = [](double a, double b) { return std::abs(a - b) < 0.02 * std::max(1.0, std::abs(b)); };
    auto keyAt = [](const std::vector<SkRegion>& regions, double u, double v) { // the area holding (u, v)
        for (const SkRegion& r : regions)
            for (const auto& t : r.triangles) {
                const double d1 = (u - t[2]) * (t[1] - t[3]) - (t[0] - t[2]) * (v - t[3]);
                const double d2 = (u - t[4]) * (t[3] - t[5]) - (t[2] - t[4]) * (v - t[5]);
                const double d3 = (u - t[0]) * (t[5] - t[1]) - (t[4] - t[0]) * (v - t[1]);
                if (!((d1 < 0 || d2 < 0 || d3 < 0) && (d1 > 0 || d2 > 0 || d3 > 0))) return r.key;
            }
        return std::string();
    };
    {
        // A 4 by 4 square with a circle inside: a ring and a disc.
        Sketch s; s.id = "sketch1"; s.nextId = 1;
        skAddRectangle(s, -2, -2, 2, 2);
        skAddCircle(s, skAddPoint(s, 0, 0), 1);
        Part p = part(s);
        std::vector<SkRegion> regions;
        std::string why;
        check(skRegions(s, p.features[0], 1, regions, &why) && regions.size() == 2, "regions: a square around a circle makes two areas: " + why);
        int automatic = 0;
        for (const SkRegion& r : regions) automatic += r.automatic;
        check(automatic == 1, "regions: only the ring is used automatically");
        const std::string disc = keyAt(regions, 0, 0), ring = keyAt(regions, 1.5, 1.5);
        check(!disc.empty() && !ring.empty() && disc != ring, "regions: the disc and the ring have their own keys");
        Out o = make(p);
        healthy(o, "regions, automatic ring");
        check(near(o.c.volume, 16 - pi), "regions: automatic is the square with a hole, volume " + std::to_string(o.c.volume));
        p.features[0].regions = {disc};
        o = make(p);
        healthy(o, "regions, the disc alone");
        check(near(o.c.volume, pi), "regions: the disc alone, volume " + std::to_string(o.c.volume));
        check(hasRoot(o, "extrude1/start") && hasRoot(o, "extrude1/side/e" + std::to_string(s.entities.back().id)), "regions: the disc's faces keep their names");
        p.features[0].regions = {ring, disc};
        o = make(p);
        healthy(o, "regions, ring and disc");
        check(near(o.c.volume, 16), "regions: ring and disc make the whole square, volume " + std::to_string(o.c.volume));
        check(!hasRoot(o, "extrude1/side/e" + std::to_string(s.entities.back().id)), "regions: the circle between picked areas leaves no wall");
        Part again;
        std::string err;
        check(parseProject(serializeProject(p), again, &err) && again.features[0].regions == p.features[0].regions, "regions survive saving: " + err);
        // The circle grows: the picks are found again by their curves.
        p.features[0].regions = {disc};
        for (SkEntity& e : p.sketches[0].entities) if (e.type == SkType::Circle) e.r = 1.5;
        o = make(p);
        check(o.b.ok && near(o.c.volume, pi * 2.25), "regions: a pick follows its circle as it grows, volume " + std::to_string(o.c.volume));
        // The circle is gone: nothing picked is left, which says so.
        Sketch square = s;
        square.entities.pop_back();
        p.sketches[0] = square;
        check(!rebuild(p).ok, "regions: a pick whose curves are gone is reported");
    }
    {
        // Two circles crossing: three areas, and the lens in both is a hole by default.
        Sketch s; s.id = "sketch1"; s.nextId = 1;
        skAddCircle(s, skAddPoint(s, -0.5, 0), 1);
        skAddCircle(s, skAddPoint(s, 0.5, 0), 1);
        Part p = part(s);
        std::vector<SkRegion> regions;
        check(skRegions(s, p.features[0], 1, regions) && regions.size() == 3, "regions: two crossing circles make three areas, got " + std::to_string(regions.size()));
        const double lens = 2 * std::acos(0.5) - 0.5 * std::sqrt(3.0);
        Out o = make(p);
        // The two crescents left touch along a line, which is shown, not refused, so only its size is checked.
        check(o.b.ok && o.m.ok && near(o.c.volume, 2 * pi - 2 * lens), "regions: crossing circles leave their overlap out, volume " + std::to_string(o.c.volume));
        for (const SkRegion& r : regions) p.features[0].regions.push_back(r.key);
        o = make(p);
        healthy(o, "regions, crossing circles, all picked");
        check(near(o.c.volume, 2 * pi - lens), "regions: all three areas make the union, volume " + std::to_string(o.c.volume));
        p.features[0].regions = {keyAt(regions, 0, 0)};
        o = make(p);
        healthy(o, "regions, the lens alone");
        check(near(o.c.volume, lens), "regions: the lens alone, volume " + std::to_string(o.c.volume));
    }
    {
        // A rectangle cut in two by a line ending on its sides: pick one half.
        Sketch s; s.id = "sketch1"; s.nextId = 1;
        skAddRectangle(s, -2, -1, 2, 1);
        skAddLine(s, skAddPoint(s, 0, -1), skAddPoint(s, 0, 1));
        Part p = part(s);
        check(!rebuild(p).ok, "regions: a line across a rectangle needs a pick");
        std::vector<SkRegion> regions;
        check(skRegions(s, p.features[0], 1, regions) && regions.size() == 2, "regions: a line across a rectangle makes two areas, got " + std::to_string(regions.size()));
        p.features[0].regions = {keyAt(regions, -1, 0)};
        Out o = make(p);
        healthy(o, "regions, half a rectangle");
        check(near(o.c.volume, 4), "regions: the left half, volume " + std::to_string(o.c.volume));
    }
}

// Extrude options: Mid plane, half the depth each side of the sketch; Thin, a wall along the curves, open or closed.
// Extrude From > Offset: from the sketch plane, a plane, a line, and a curved face it then follows.
static void extrudeFromTests() {
    std::puts("[G] Extrude offset from a reference");
    auto zRange = [](const Build& b, double& lo, double& hi) {
        Bnd_Box box;
        BRepBndLib::Add(b.shape, box);
        double x0, y0, x1, y1;
        box.Get(x0, y0, lo, x1, y1, hi);
    };
    auto kernelVolume = [](const Build& b) { GProp_GProps g; BRepGProp::VolumeProperties(b.shape, g); return g.Mass(); };
    auto extrude = [](const std::string& id, const std::string& sketch, Op op, double depth) { Feature f; f.id = id; f.kind = Kind::Extrude; f.op = op; f.sketch = sketch; f.c = depth; return f; };
    const double tol = 1e-3; // the box has the kernel's tolerance around it
    { // offset from its own sketch plane
        Part p; p.sketches = {rectSketch(2, 1)};
        Feature f = extrude("extrude1", "sketch1", Op::Base, 2);
        f.startType = Feature::StartOffset; f.fromDistance = 3;
        p.features = {f};
        Out o = make(p);
        healthy(o, "extrude offset from its sketch");
        double lo, hi; zRange(o.b, lo, hi);
        check(std::abs(lo - 3) < tol && std::abs(hi - 5) < tol, "offset 3 from the sketch, depth 2: from 3 to 5, got " + std::to_string(lo) + " to " + std::to_string(hi));
        Part again;
        std::string err;
        check(parseProject(serializeProject(p), again, &err) && again.features[0].startType == Feature::StartOffset && again.features[0].fromDistance == 3, "the start survives saving: " + err);
    }
    { // from a plane 4 above, offset 0.5 more
        Part p; p.sketches = {rectSketch(2, 1)};
        Feature plane; plane.id = "plane1"; plane.kind = Kind::Plane; plane.c = 4; plane.planeRefs = {PlaneRef{PlaneRef::Plane, "0"}};
        Feature f = extrude("extrude1", "sketch1", Op::Base, 2);
        f.startType = Feature::StartOffset; f.fromDistance = 0.5; f.startRefs = {PlaneRef{PlaneRef::Plane, "plane1"}};
        p.features = {plane, f};
        Out o = make(p);
        healthy(o, "extrude offset from a plane");
        double lo, hi; zRange(o.b, lo, hi);
        check(std::abs(lo - 4.5) < tol && std::abs(hi - 6.5) < tol, "from a plane at 4, offset 0.5, depth 2: from 4.5 to 6.5, got " + std::to_string(lo) + " to " + std::to_string(hi));
        Part again;
        std::string err;
        check(parseProject(serializeProject(p), again, &err) && again.features[1].startRefs.size() == 1 && again.features[1].startRefs[0].key == "plane1", "the start reference survives saving: " + err);
    }
    { // a plane from two lines (the X and Y axes) and one from a sketch's own plane: both the XY plane, so 4 above it
        auto planeOf = [](const Out& o, const std::string& id) -> const RefPlane* { for (const RefPlane& p : o.b.planes) if (p.id == id) return &p; return nullptr; };
        auto normalOf = [](const RefPlane* p, double n[3]) { n[0] = p->x[1] * p->y[2] - p->x[2] * p->y[1]; n[1] = p->x[2] * p->y[0] - p->x[0] * p->y[2]; n[2] = p->x[0] * p->y[1] - p->x[1] * p->y[0]; };
        for (int kind = 0; kind < 2; ++kind) {
            Part p; p.sketches = {rectSketch(2, 1)};
            Feature plane; plane.id = "plane1"; plane.kind = Kind::Plane; plane.c = 4;
            plane.planeRefs = kind == 0 ? std::vector<PlaneRef>{PlaneRef{PlaneRef::Axis, "0"}, PlaneRef{PlaneRef::Axis, "1"}}
                                        : std::vector<PlaneRef>{PlaneRef{PlaneRef::Plane, std::string(kSketchPlanePrefix) + "sketch1"}};
            Feature f = extrude("extrude1", "sketch1", Op::Base, 2);
            f.startType = Feature::StartOffset; f.fromDistance = 0; f.startRefs = {PlaneRef{PlaneRef::Plane, "plane1"}};
            p.features = {plane, f};
            Out o = make(p);
            healthy(o, kind == 0 ? "a plane through two lines" : "a plane on a sketch's plane");
            double lo, hi; zRange(o.b, lo, hi);
            check(std::abs(std::abs(lo) - 4) < tol || std::abs(std::abs(hi) - 4) < tol, std::string(kind == 0 ? "two lines" : "a sketch's plane") + " makes the XY plane, offset 4: got " + std::to_string(lo) + " to " + std::to_string(hi));
        }
        { // A plane not worked out yet (one line alone), in a part with nothing else: a warning saying why, not a rejected rebuild.
            Part p;
            Feature plane; plane.id = "plane1"; plane.kind = Kind::Plane; plane.planeRefs = {PlaneRef{PlaneRef::Axis, "0"}};
            p.features = {plane};
            Out o = make(p);
            check(o.b.error.empty() && !o.b.issues.empty(), "a plane from one line alone warns, and the part still builds: " + o.b.error);
        }
        { // The X axis and a point on it, in an empty part: normal to X there (the user's report: line and point did nothing)
            Part p;
            Sketch s; s.id = "sketch1"; s.plane = 0;
            s.points.push_back({1, 2.5, 0});
            p.sketches = {s};
            Feature plane; plane.id = "plane1"; plane.kind = Kind::Plane; plane.c = 0;
            plane.planeRefs = {PlaneRef{PlaneRef::Axis, "0"}, PlaneRef{PlaneRef::Point, std::string(kSketchPointPrefix) + "sketch1|1"}};
            p.features = {plane};
            Out o = make(p);
            const RefPlane* pl = planeOf(o, "plane1");
            double n[3] = {0, 0, 0};
            if (pl) normalOf(pl, n);
            check(o.b.error.empty() && pl && std::abs(std::abs(n[0]) - 1) < 1e-9 && std::abs(pl->origin[0] - 2.5) < 1e-9, "the X axis and a point make the plane normal to X through the point: " + o.b.error);
        }
        { // An arc and its end point: normal to the arc there. A quarter circle about the origin from (1,0) to (0,1).
            Part p;
            Sketch s; s.id = "sketch1"; s.plane = 0;
            s.points = {{1, 0, 0}, {2, 1, 0}, {3, 0, 1}};
            SkEntity arc; arc.id = 4; arc.type = SkType::Arc; arc.p0 = 1; arc.p1 = 2; arc.p2 = 3; arc.r = 1;
            s.entities = {arc};
            p.sketches = {s};
            Feature plane; plane.id = "plane1"; plane.kind = Kind::Plane; plane.c = 0;
            plane.planeRefs = {PlaneRef{PlaneRef::Edge, std::string(kSketchCurvePrefix) + "sketch1|4"}, PlaneRef{PlaneRef::Point, std::string(kSketchPointPrefix) + "sketch1|3"}};
            p.features = {plane};
            Out o = make(p);
            const RefPlane* pl = planeOf(o, "plane1");
            double n[3] = {0, 0, 0};
            if (pl) normalOf(pl, n);
            check(o.b.error.empty() && pl && std::abs(std::abs(n[0]) - 1) < 1e-6 && std::abs(pl->origin[1] - 1) < 1e-9, "an arc and its end make the plane normal to the arc there: " + o.b.error);
        }
    }
    { // from the X axis, a line in the sketch's plane, offset 1
        Part p; p.sketches = {rectSketch(2, 1)};
        Feature f = extrude("extrude1", "sketch1", Op::Base, 2);
        f.startType = Feature::StartOffset; f.fromDistance = 1; f.startRefs = {PlaneRef{PlaneRef::Axis, "0"}};
        p.features = {f};
        Out o = make(p);
        healthy(o, "extrude offset from a line");
        double lo, hi; zRange(o.b, lo, hi);
        check(std::abs(lo - 1) < tol && std::abs(hi - 3) < tol, "from the X axis, offset 1: from 1 to 3, got " + std::to_string(lo) + " to " + std::to_string(hi));
    }
    { // from a curved face: a 0.5 square from above, starting where it first meets a lying cylinder's wall, 0.5 deep
        Sketch round; round.id = "sketch1"; round.plane = 2; // YZ, so the cylinder lies along X
        round.points = {{1, 0, 0}};
        SkEntity c; c.id = 11; c.type = SkType::Circle; c.p0 = 1; c.r = 1;
        round.entities = {c};
        round.nextId = 100;
        Sketch below = rectSketch(0.5, 0.5, "sketch2");
        below.offset = 3; // above the wall: the top of the wall is met first, the bottom never
        Feature cyl = extrude("extrude1", "sketch1", Op::Base, 4); cyl.endType = Feature::EndMidPlane;
        Feature boss = extrude("extrude2", "sketch2", Op::Union, 0.5);
        boss.startType = Feature::StartOffset; boss.startRefs = {PlaneRef{PlaneRef::Face, "extrude1/side/e11"}};
        Part p; p.sketches = {round, below}; p.features = {cyl, boss};
        Out o = make(p);
        healthy(o, "extrude starting on a curved face");
        // From the wall's top, 0.5 up: 0.25 * 0.5 added. From below the sketch would meet the bottom of the wall first,
        // and 0.5 up from there is inside the cylinder.
        const double expected = 3.14159265358979 * 4 + 0.125;
        check(o.b.ok && std::abs(kernelVolume(o.b) - expected) < 1e-3, "it follows the wall, adding 0.125: volume " + std::to_string(kernelVolume(o.b)) + ", expected " + std::to_string(expected));
        bool curvedEnd = false;
        for (const FaceRec& r : o.b.faces)
            if (r.root == "extrude2/end") curvedEnd = curvedEnd || BRepAdaptor_Surface(r.face).GetType() == GeomAbs_Cylinder;
        check(curvedEnd, "its end is the wall moved up by the depth, so it's round too");
    }
}

// The user's part where a cut came back from the kernel flagged invalid at both tolerances, and the edit was refused:
// now it's kept with a warning, and the slivers it leaves, too thin to mesh, are left out, so the part meshes.
static void flawedCutKept() {
    std::puts("[G] A cut the kernel flags is kept");
    Part p;
    std::string err;
    check(loadProject("tests/parts/cut_kernel_flags_result.anv", p, &err), "the part loads: " + err);
    Out o = make(p);
    bool warned = false;
    for (const Issue& i : o.b.issues) if (i.sev == Issue::Warn && i.msg.find("calls this result flawed") != std::string::npos) warned = true;
    check(o.b.ok, "the flagged cut is kept, not refused: " + o.b.error);
    check(warned, "and it says so");
    check(o.m.ok && o.c.openEdges == 0, "it meshes, with no open edges: " + std::to_string(o.c.openEdges));
}

// The user's guardrail end: a swept surface, a surface extruded across it, and a Split Line (Intersection) that has to
// cut the swept surface body's faces. Its sweep's free borders have to come into a sketch as references: the straight
// ones as lines, the curved ones as the sketch's Nurbs, and a free curve ending on one has to solve tangent to it.
static void surfaceSplitAndBorderRefs() {
    std::puts("[G] A surface body split by a surface, and its free borders as sketch references");
    Part p;
    std::string err;
    check(loadProject("tests/parts/surface_split_by_surface.anv", p, &err), "the part loads: " + err);
    Out o = make(p);
    check(o.b.ok, "it builds: " + o.b.error);
    std::set<std::string> pieces;
    for (const FaceRec& r : o.b.faces)
        if (r.root.rfind("splitline1/sweep2/", 0) == 0 && (r.root.size() > 3 && (r.root.compare(r.root.size() - 3, 3, "/s1") == 0 || r.root.compare(r.root.size() - 3, 3, "/s2") == 0))) pieces.insert(r.root);
    check(pieces.size() >= 10, "each of the sweep's five faces is cut in two by the surface: " + std::to_string(pieces.size()) + " pieces");
    check(o.m.ok, "it meshes");

    // The sweep before the split: its free borders, by the key the mesher gives them.
    Part before = p;
    before.features.erase(std::remove_if(before.features.begin(), before.features.end(), [](const Feature& f) { return f.kind == Kind::SplitLine; }), before.features.end());
    Out b = make(before);
    check(b.b.ok, "the part builds without the split: " + b.b.error);
    const Feature* red = findFeature(before, "extrude2");
    const Sketch* base = red ? findSketch(before, red->sketch) : nullptr; // the surface's sketch, where the user drew against the sweep's borders
    check(base != nullptr, "the part has the surface's sketch");
    if (!base || !b.b.ok) return;
    TopTools_IndexedDataMapOfShapeListOfShape e2f;
    TopExp::MapShapesAndAncestors(b.b.shape, TopAbs_EDGE, TopAbs_FACE, e2f);
    // A reference whose name is gone (as when a face upstream is renamed) is re-attached to the edge where it was, under
    // that edge's name, instead of being lost.
    for (int i = 1; i <= e2f.Extent(); ++i) {
        if (e2f(i).Extent() != 1) continue;
        std::string root;
        for (const FaceRec& r : b.b.faces) if (r.face.IsSame(e2f(i).First())) root = r.root;
        if (root.rfind("sweep2/", 0) != 0) continue;
        BRepAdaptor_Curve c(TopoDS::Edge(e2f.FindKey(i)));
        const gp_Pnt mid = c.Value(0.5 * (c.FirstParameter() + c.LastParameter()));
        const double near[3] = {mid.X(), mid.Y(), mid.Z()};
        Sketch s = *base;
        const std::string key = edgeKey(root, kOpenEdgeSide);
        if (!skAddEdgeRef(s, b.b.shape, b.b.faces, key, near, b.b.resolved.scale)) continue;
        s.refs.back().key = edgeKey("renamed/face", kOpenEdgeSide);
        std::vector<std::string> missing;
        std::vector<std::tuple<int, std::string, std::string>> reattached;
        skUpdateRefs(s, b.b.shape, b.b.faces, b.b.resolved.scale, &missing, nullptr, nullptr, nullptr, &reattached);
        check(missing.empty() && reattached.size() == 1 && s.refs.back().key == key,
              "a reference whose name is gone is re-attached to the edge where it was: " + std::to_string(missing.size()) + " lost, " + std::to_string(reattached.size()) + " re-attached, now " + s.refs.back().key);
        break;
    }
    int curved = 0, straight = 0, curvedOk = 0, straightOk = 0;
    Sketch withRef = *base;
    int splineRef = 0;
    for (int i = 1; i <= e2f.Extent(); ++i) {
        if (e2f(i).Extent() != 1) continue;
        std::string root;
        for (const FaceRec& r : b.b.faces) if (r.face.IsSame(e2f(i).First())) root = r.root;
        if (root.rfind("sweep2/", 0) != 0) continue;
        BRepAdaptor_Curve c(TopoDS::Edge(e2f.FindKey(i)));
        const gp_Pnt mid = c.Value(0.5 * (c.FirstParameter() + c.LastParameter()));
        const double near[3] = {mid.X(), mid.Y(), mid.Z()};
        Sketch s = *base;
        const int id = skAddEdgeRef(s, b.b.shape, b.b.faces, edgeKey(root, kOpenEdgeSide), near, b.b.resolved.scale);
        const SkEntity* e = id ? findEntity(s, id) : nullptr;
        // What it looks like in the sketch decides what it has to become: a curved edge seen edge-on is straight there,
        // and one along the sketch's normal is a point, which no curve can follow.
        std::vector<std::pair<double, double>> seen;
        for (int k = 0; k <= 16; ++k) {
            const gp_Pnt q = c.Value(c.FirstParameter() + (c.LastParameter() - c.FirstParameter()) * k / 16);
            const double w[3] = {q.X(), q.Y(), q.Z()};
            double u, vv;
            worldToSketch(s, w, b.b.resolved.scale, u, vv);
            seen.push_back({u, vv});
        }
        const double cx = seen.back().first - seen.front().first, cy = seen.back().second - seen.front().second, chord = std::hypot(cx, cy);
        double extent = 0, off = 0;
        for (const auto& [u, vv] : seen) {
            extent = std::max(extent, std::hypot(u - seen.front().first, vv - seen.front().second));
            if (chord > 1e-6) off = std::max(off, std::abs((u - seen.front().first) * cy - (vv - seen.front().second) * cx) / chord);
        }
        if (extent < 1e-4) { check(!e, "a border along the sketch's normal gives no reference"); continue; }
        if (off < 1e-4 * extent) { ++straight; if (e && e->type == SkType::Line) ++straightOk; }
        else {
            ++curved;
            if (e && e->type == SkType::Nurbs) { ++curvedOk; if (!splineRef) { withRef = s; splineRef = id; } }
        }
    }
    check(straight > 0 && straightOk == straight, "every border straight in the sketch becomes a line reference: " + std::to_string(straightOk) + " of " + std::to_string(straight));
    check(curved > 0 && curvedOk == curved, "every border curved in the sketch becomes a Nurbs reference: " + std::to_string(curvedOk) + " of " + std::to_string(curved));
    if (!splineRef) return;
    std::vector<std::string> missing;
    skUpdateRefs(withRef, b.b.shape, b.b.faces, b.b.resolved.scale, &missing);
    check(missing.empty(), "the Nurbs reference finds its edge again");
    // A free curve whose end is held on it, and tangent to it: dropped near the middle of the reference, as on screen.
    // (Past its very end there's only the end point to sit on, where On curve's distance is a cone the solver can't
    // read well; the user's own part, tested next, solves with its end on the curve.)
    const SkEntity ref = *findEntity(withRef, splineRef);
    const std::vector<int> refCtrl = skControlIds(ref);
    const SkPoint end = *findPoint(withRef, refCtrl[refCtrl.size() / 2]);
    std::vector<int> ids;
    for (int k = 0; k < 4; ++k) ids.push_back(skAddPoint(withRef, end.x - 30 + 10 * k, end.y + 20 - 5 * k));
    const int curve = skAddControlCurve(withRef, SkType::Nurbs, ids);
    skAddConstraint(withRef, ConType::PointOnEntity, ids.back(), splineRef);
    skAddConstraint(withRef, ConType::Tangent, curve, splineRef);
    const SolveResult solved = solveSketch(withRef);
    check(solved.ok, "a free curve ends on the projected spline, tangent to it: residual " + std::to_string(solved.residual));
}
// The user's windmill: a 3D line between two sketches' points, a plane square to it, the profile on that plane, swept and
// mirrored, and a surface extruded and repeated, split by the sweeps. The line leans almost as much along X as along Y,
// where the kernel's own choice of a plane's sideways axis swaps: a small edit turned the profile by 90 degrees.
static void leaningPathTests() {
    std::puts("[G] A plane square to a leaning 3D line keeps its way round, and everything follows in one build");
    Part p;
    std::string err;
    check(loadProject("tests/parts/windmill_leaning_path.anv", p, &err), "the part loads: " + err);
    auto keep = [&](const Build& b) { // what the app writes back after a build
        for (Sketch& s : p.sketches) if (const Sketch* r = findSketch(b.resolved, s.id)) s = *r;
        for (Feature& f : p.features) if (const Feature* r = findFeature(b.resolved, f.id)) f = *r;
    };
    auto plane = [](const Build& b) { for (const RefPlane& r : b.planes) if (r.id == "plane3") return r; return RefPlane{}; };
    auto turned = [](const double a[3], const double b[3]) { return std::acos(std::clamp(a[0] * b[0] + a[1] * b[1] + a[2] * b[2], -1.0, 1.0)) * 180 / 3.14159265358979323846; };
    Build b = rebuild(p);
    check(b.ok, "it builds: " + b.error);
    RefPlane first = plane(b), last = first;
    check(turned(first.x, std::array<double, 3>{0.999641455678374, 0, 0.02677611041995637}.data()) < 0.1, "the plane lies as the saved profile did");
    keep(b);
    // The edits of the day: the beams' height, then the foot's place, back and forth across the diagonal.
    auto dim = [&](const std::string& sketch, int id, double v) { for (Sketch& s : p.sketches) if (s.id == sketch) for (SkConstraint& c : s.constraints) if (c.id == id) c.value = v; };
    for (Feature& f : p.features) if (f.id == "plane2") f.c = 14600;
    b = rebuild(p);
    check(b.ok && std::abs(plane(b).origin[2] - 14600) < 1e-6, "the plane follows the line's end in the same build: " + std::to_string(plane(b).origin[2]));
    double most = 0;
    for (double x : {1800.0, 1760.0, 1750.0, 1740.0, 1700.0, 1600.0, 1750.0, 1800.0}) {
        dim("sketch1", 7, x);
        keep(b);
        dim("sketch1", 7, x);
        b = rebuild(p);
        if (!b.ok) { check(false, "it builds with the foot moved: " + b.error); break; }
        const RefPlane now = plane(b);
        most = std::max(most, turned(last.x, now.x));
        last = now;
        // Built again with nothing changed, nothing moves: no stale sketch was read the first time.
        Part again = p;
        for (Sketch& s : again.sketches) if (const Sketch* r = findSketch(b.resolved, s.id)) s = *r;
        for (Feature& f : again.features) if (const Feature* r = findFeature(b.resolved, f.id)) f = *r;
        const Build b2 = rebuild(again);
        const RefPlane same = plane(b2);
        double off = 0;
        for (int i = 0; i < 3; ++i) off = std::max({off, std::abs(same.origin[i] - now.origin[i]), 1e3 * std::abs(same.x[i] - now.x[i]), 1e3 * std::abs(same.y[i] - now.y[i])});
        check(off < 1e-5, "one build brings everything up to date, at " + std::to_string(x) + ": the next moves it by " + std::to_string(off));
    }
    check(most < 3, "small edits turn the plane by little: " + std::to_string(most) + " degrees at most");
    Part back;
    check(parseProject(serializeProject(b.resolved), back, &err) && findFeature(back, "plane3")->framed && turned(findFeature(back, "plane3")->frameX, findFeature(b.resolved, "plane3")->frameX) < 1e-4, "the plane's way round is saved: " + err);

    // The split, by whole surface bodies: one face names each, as the Bodies box stores it, and every face of it is cut.
    loadProject("tests/parts/windmill_leaning_path.anv", p, &err);
    p.features.pop_back(); // the deleted faces
    Feature& split = p.features.back();
    std::map<std::string, int> byFaces, byBodies;
    auto count = [&](std::map<std::string, int>& into) {
        const Build o = rebuild(p);
        check(o.ok, "the split builds: " + o.error);
        for (const Issue& i : o.issues) if (i.msg.rfind("splitline1", 0) == 0) std::printf("  %s\n", i.msg.c_str());
        for (const FaceRec& r : o.faces) if (r.root.rfind("splitline1/", 0) == 0) ++into[r.root.substr(0, r.root.rfind("/s"))];
    };
    count(byFaces);
    split.splitFaces.clear();
    for (int i = 0; i < 8; ++i) split.splitTargets.push_back((i ? "sketchpattern2/" + std::to_string(i) + "/" : std::string()) + "extrude2/side/" + (i % 2 ? "e6" : "e8"));
    count(byBodies);
    check(byBodies.size() == 16, "both faces of all eight surfaces are cut: " + std::to_string(byBodies.size()) + " of 16");
    check(byBodies == byFaces, "picking bodies cuts what picking all their faces does");

    // The same part after the turn: the cutters stop short in one face of several surfaces. Each surface with a face left
    // whole says so, those with their other face cut too.
    check(loadProject("tests/parts/windmill_split_stops_short.anv", p, &err), "the turned part loads: " + err);
    b = rebuild(p);
    check(b.ok, "it builds: " + b.error);
    std::set<std::string> halfCut, told;
    for (const FaceRec& r : b.faces)
        for (const char* wall : {"e6", "e8"}) if (r.root.size() > 2 && r.root.rfind("splitline1/", 0) != 0 && r.root.find("extrude2/side/") != std::string::npos && r.root.compare(r.root.size() - 2, 2, wall) == 0) halfCut.insert(r.root);
    for (const Issue& i : b.issues) if (i.msg.rfind("splitline1", 0) == 0) told.insert(i.roots.begin(), i.roots.end());
    std::string silent;
    for (const std::string& root : halfCut) if (!told.count(root)) silent += root + " ";
    check(!halfCut.empty() && silent.empty(), std::to_string(halfCut.size()) + " faces left whole, each named in a warning; not: " + silent);
}

// The user's next step on the same part: a surface extruded from a sketch On and Tangent to the sweep's projected border
// (the sketch has to solve), then Split Line (Intersection) of that surface by the sweep. Measured on this part, the sweep
// crosses the extruded surface but its crossing stops 21.6 short of the surface's edge on both sides, so no split line
// can cut it in two (SolidWorks refuses it too): it stays whole and the split line has to say how far short it stops.
static void surfaceExtrudeSplitBySweep() {
    std::puts("[G] A surface extruded tangent to a projected border, crossed short by the swept surface");
    Part p;
    std::string err;
    check(loadProject("tests/parts/surface_split_extrude_by_sweep.anv", p, &err), "the part loads: " + err);
    Out o = make(p);
    check(o.b.ok, "it builds, its sketch tangent to the projected spline solved: " + o.b.error);
    int pieces = 0;
    for (const FaceRec& r : o.b.faces) if (r.root.rfind("splitline5/extrude2/", 0) == 0) ++pieces;
    check(pieces == 0, "a crossing that stops inside the face doesn't cut it: " + std::to_string(pieces) + " pieces");
    std::string said;
    for (const Issue& i : o.b.issues) if (i.msg.find("splitline5: the cutting surface crosses the faces but stops") == 0) said = i.msg;
    check(said.find("stops 21.") != std::string::npos && said.find(" inside")  != std::string::npos, "the split line says how far short the crossing stops: " + (said.empty() ? std::string("nothing said") : said));
}
// Sketches moved in the tree are "earlier" by where they stand, not when they were made, while a sketch that uses
// another's points stays after it. A part's own default material is what faces without one get, and it is saved, as
// bodies hidden with H are.
static void treeOrderAndPartDefaults() {
    std::puts("[G] Sketch order follows the tree; a part's own default material; hidden bodies saved");
    Part p;
    p.features.push_back({});
    p.features.back().id = "box1"; p.features.back().kind = Kind::Plane;
    p.features.push_back({});
    p.features.back().id = "box2"; p.features.back().kind = Kind::Plane;
    Sketch a, b, c;
    a.id = "sketch1"; a.after = "box2";    // made first, then moved below box2
    b.id = "sketch2"; b.after = kSketchAtTop;
    c.id = "sketch3"; c.after = kSketchAtTop; // uses a point of sketch1, so it must stay after it
    c.refs.push_back({std::string(kSketchPointPrefix) + "sketch1|1"});
    p.sketches = {a, b, c};
    orderSketchesByTree(p);
    std::string order;
    for (const Sketch& s : p.sketches) order += s.id + " ";
    check(order == "sketch2 sketch1 sketch3 ", "the sketch list follows the tree, a sketch using another after it: " + order);
    check(sketchName(p, p.sketches[0]) == "Sketch1" && p.sketches[0].id == "sketch2", "automatic names follow the order, ids don't change");

    Material own; own.name = "Steel"; own.color[0] = 0.2;
    p.materials.push_back(own);
    check(&faceMaterial(p, "box1/top", "box1") == &defaultMaterial(), "without a default of its own, the built-in Default");
    p.defaultMaterial = "Steel";
    check(faceMaterial(p, "box1/top", "box1").name == "Steel", "the part's own default is what faces without a material get");
    p.hiddenRoots.insert("box2/top");
    Part q;
    std::string err;
    check(parseProject(serializeProject(p), q, &err) && q.defaultMaterial == "Steel" && q.hiddenRoots.count("box2/top"), "the default material and hidden bodies are saved: " + err);
}

static void extrudeOptions() {
    std::puts("[G] Extrude mid plane and thin");
    auto extrude = [](const std::string& sketch) { Feature f; f.id = "extrude1"; f.kind = Kind::Extrude; f.op = Op::Base; f.sketch = sketch; f.c = 2; return f; };
    auto hasFace = [](const Out& o, const std::string& root) { for (const auto& f : o.m.faces) if (f.root == root) return true; return false; };
    {
        Part p; p.sketches = {rectSketch(2, 1)};
        Feature f = extrude("sketch1"); f.endType = Feature::EndMidPlane;
        p.features = {f};
        Out o = make(p);
        healthy(o, "mid plane extrude");
        double lo = 1e9, hi = -1e9;
        for (const Vert& v : o.m.verts) { lo = std::min(lo, v.p[2]); hi = std::max(hi, v.p[2]); }
        check(std::abs(lo + 1) < 1e-6 && std::abs(hi - 1) < 1e-6, "a mid plane extrude of 2 goes from -1 to 1: " + std::to_string(lo) + " to " + std::to_string(hi));
        Part again;
        std::string err;
        check(parseProject(serializeProject(p), again, &err) && again.features[0].endType == Feature::EndMidPlane, "mid plane survives saving: " + err);
    }
    {
        // An open L, 2 along and 1 up, as a wall 0.1 thick: three times its length's worth, give or take the corner.
        Sketch s; s.id = "sketch1";
        s.points = {{1, 0, 0}, {2, 2, 0}, {3, 2, 1}};
        SkEntity a; a.id = 11; a.p0 = 1; a.p1 = 2;
        SkEntity b; b.id = 12; b.p0 = 2; b.p1 = 3;
        s.entities = {a, b};
        s.nextId = 100;
        Part p; p.sketches = {s};
        Feature f = extrude("sketch1"); f.thin = true; f.thickness = 0.1;
        p.features = {f};
        Out o = make(p);
        healthy(o, "thin open extrude");
        const double expected = 3 * 0.1 * 2;
        check(std::abs(o.c.volume - expected) < 0.05 * expected, "a thin wall along an open L has its length times its thickness times its depth: " + std::to_string(o.c.volume));
        check(hasFace(o, "extrude1/side/e11") && hasFace(o, "extrude1/side/e11/thin") && hasFace(o, "extrude1/side/e12/thin") && hasFace(o, "extrude1/side/e11/cap0") && hasFace(o, "extrude1/side/e12/cap1"),
              "its walls are named after their curves: the curve, its thin side, and caps at the open ends");
        p.features[0].thinSide = 2;
        Out mid = make(p);
        healthy(mid, "thin open extrude, both sides");
        check(std::abs(mid.c.volume - expected) < 0.05 * expected && hasFace(mid, "extrude1/side/e11/thin2") && !hasFace(mid, "extrude1/side/e11"), "half each way, the curve itself is inside the wall: " + std::to_string(mid.c.volume));
        std::string err;
        check(writeFbx(o.m, g_outDir + "/thin_open_wall.fbx", &err), "thin wall FBX: " + err); // for tools/check_fbx.py
    }
    {
        // Curves: an open spline (a pen segment), a closed ellipse, and a line joined smoothly to a spline. The wall is
        // about as big as the curve's length times the thickness, and its walls are named after their curves.
        auto curveLength = [](const Sketch& s, int id) { std::vector<std::pair<double, double>> pts; skCurvePolyline(s, *findEntity(s, id), pts); double l = 0; for (size_t i = 0; i + 1 < pts.size(); ++i) l += std::hypot(pts[i + 1].first - pts[i].first, pts[i + 1].second - pts[i].second); return l; };
        Sketch s; s.id = "sketch1";
        const int a = skAddPoint(s, 0, 0), b = skAddPoint(s, 3, 0);
        const int arch = skAddBezierSegment(s, a, skAddPoint(s, 0.5, 1.5), skAddPoint(s, 2.5, 1.5), b);
        const double length = curveLength(s, arch);
        for (int side : {0, 1, 2}) {
            Part p; p.sketches = {s};
            Feature f = extrude("sketch1"); f.thin = true; f.thickness = 0.1; f.thinSide = side;
            p.features = {f};
            Out o = make(p);
            healthy(o, "thin wall along a spline, side " + std::to_string(side));
            const double expected = length * 0.1 * 2;
            check(std::abs(o.c.volume - expected) < 0.05 * expected, "a thin wall along a spline is its length times its thickness, side " + std::to_string(side) + ": " + std::to_string(o.c.volume) + " for " + std::to_string(expected));
            check(hasFace(o, "extrude1/side/e" + std::to_string(arch) + (side == 2 ? "/thin2" : "/thin")) && hasFace(o, "extrude1/side/e" + std::to_string(arch) + "/cap0"), "the spline's wall and its caps are named after it");
            std::string err;
            if (side == 0) check(writeFbx(o.m, g_outDir + "/thin_spline_wall.fbx", &err), "thin spline wall FBX: " + err); // for tools/check_fbx.py
        }
        // A closed ellipse 2 by 1 (half axes), thin outward: a ring of its perimeter times the thickness, give or take.
        Sketch e; e.id = "sketch1";
        const int c = skAddPoint(e, 0, 0), axis = skAddPoint(e, 2, 0);
        const int ellipse = skAddEllipse(e, c, axis, 1);
        Part pe; pe.sketches = {e};
        Feature fe = extrude("sketch1"); fe.thin = true; fe.thickness = 0.05;
        pe.features = {fe};
        Out oe = make(pe);
        healthy(oe, "thin wall around an ellipse");
        check(hasFace(oe, "extrude1/side/e" + std::to_string(ellipse) + "/thin") && hasFace(oe, "extrude1/side/e" + std::to_string(ellipse) + "/thin/b"), "its offset's two halves have their own names");
        // The exact solid's volume, not the game mesh's, whose straight segments follow the face counts: a ring of the
        // perimeter times the thickness, plus or minus pi t squared for going outward or inward.
        const double perimeter = 3.14159265358979 * (3 * 3 - std::sqrt((3 * 2 + 1) * (2 + 3 * 1))); // Ramanujan, for half axes 2 and 1
        for (double t : {0.2, 0.05, 0.01})
            for (int side : {0, 1}) {
                pe.features[0].thickness = t;
                pe.features[0].thinSide = side;
                Out ot = make(pe);
                GProp_GProps props;
                if (ot.b.ok) BRepGProp::VolumeProperties(ot.b.shape, props);
                const double ring = ot.b.ok ? props.Mass() / 2 : 0, expected = perimeter * t + (side ? -1 : 1) * 3.14159265358979 * t * t;
                check(ot.b.ok && std::abs(ring - expected) < 0.01 * expected, "a thin ellipse " + std::to_string(t) + " thick, side " + std::to_string(side) + ", is the ring it should be: " + std::to_string(ring) + " for " + std::to_string(expected) + " " + ot.b.error);
            }
    }
    {
        // A closed rectangle 2 by 1 as a thin wall: a ring, the inside left open.
        Part p; p.sketches = {rectSketch(2, 1)};
        Feature f = extrude("sketch1"); f.thin = true; f.thickness = 0.1; f.thinSide = 2;
        p.features = {f};
        Out o = make(p);
        healthy(o, "thin closed extrude");
        const double ring = (2.1 * 1.1 - 1.9 * 0.9) * 2;
        check(std::abs(o.c.volume - ring) < 1e-3, "a thin rectangle half each way is a ring: " + std::to_string(o.c.volume) + " for " + std::to_string(ring));
        Part again;
        std::string err;
        check(parseProject(serializeProject(p), again, &err) && again.features[0].thin && std::abs(again.features[0].thickness - 0.1) < 1e-12 && again.features[0].thinSide == 2, "a thin wall survives saving: " + err);
    }
}

// Materials: each face carries its feature's material, which the file keeps and the FBX turns into slots.
// Eight blocks in a row along y, each in one of eight materials, the carbine's colors: butt1 is Wood, and pad1, last,
// shows its back.
static Part materialsPart() {
    Part p;
    struct M { const char* name; double r, g, b, metallic, roughness; };
    const M list[8] = {{"Gunmetal", 0.3, 0.32, 0.35, 0, 0.5}, {"Steel", 0.62, 0.64, 0.68, 0.913, 0.122}, {"Wood", 0.55, 0.33, 0.18, 0, 0.5}, {"Tape", 0.2, 0.42, 0.75, 0, 0.5},
                       {"Paint", 0.9, 0.45, 0.15, 0, 0.5}, {"Copper", 0.78, 0.45, 0.25, 0, 0.5}, {"Rubber", 0.12, 0.12, 0.13, 0, 0.5}, {"Mag", 0.55, 0.7, 0.78, 0, 0.5}};
    const char* ids[8] = {"receiver1", "tube1", "butt1", "grip1", "guard1", "collar1", "stock1", "pad1"};
    for (int i = 0; i < 8; ++i) {
        Material m;
        m.name = list[i].name;
        m.color[0] = list[i].r; m.color[1] = list[i].g; m.color[2] = list[i].b;
        m.metallic = list[i].metallic; m.roughness = list[i].roughness;
        p.materials.push_back(m);
        prim(p, ids[i], Shape::Block, i == 0 ? Op::Base : Op::Union, 0, i * 1.0, 0, 1, 1, 1).material = list[i].name;
    }
    return p;
}

static void materialsExport() {
    std::puts("[G] Materials");
    Part p = materialsPart();
    std::string err;
    check(p.materials.size() == 8 && findMaterial(p, "Wood") && std::abs(findMaterial(p, "Wood")->color[0] - 0.55) < 1e-12, "the part has eight materials with their colors");
    Part again;
    check(parseProject(serializeProject(p), again, &err) && again.materials.size() == 8 && findFeature(again, "butt1") && findFeature(again, "butt1")->material == "Wood", "materials survive saving: " + err);
    Out o = make(p);
    healthy(o, "eight materials");
    std::set<std::string> used;
    for (const auto& f : o.m.faces) used.insert(f.material.name);
    check(used.size() == 8 && !used.count("Default"), "its faces use all eight, and none is left on Default: " + std::to_string(used.size()));
    const FaceStat* butt = nullptr;
    for (const auto& f : o.m.faces) if (f.feature == "butt1") butt = &f;
    check(butt && butt->material.name == "Wood", "a face takes its own feature's material");

    // A material set on one face wins over its feature's, and PBR values come through saving.
    Part painted = p;
    // By name, not by count or place: the library grows as examples are added.
    Material glass, worn;
    for (const Material& m : materialLibrary()) { if (m.name == "Glass") glass = m; if (m.name == "Worn painted metal") worn = m; }
    check(glass.name == "Glass" && glass.transparency > 0.5 && worn.name == "Worn painted metal" && !worn.graph.empty(),
              "the library has glass see-through and the worn paint with its nodes");
    {
        // The user's own library: a folder of .xmat files, kept whole, nodes and all.
        std::error_code e;
        const std::filesystem::path dir = std::filesystem::temp_directory_path() / "anvil_material_library_test";
        std::filesystem::remove_all(dir, e);
        Material worn = materialLibrary().back();
        worn.name = "Worn: blue/paint";
        worn.preview = 2;
        bool replaced = true;
        check(saveLibraryMaterial(dir.string(), worn, &replaced) && !replaced, "material library: a new material saved");
        check(std::filesystem::exists(dir / "Worn_ blue_paint.xmat", e), "material library: a name Windows refuses becomes a file name it takes");
        worn.roughness = 0.31;
        check(saveLibraryMaterial(dir.string(), worn, &replaced) && replaced, "material library: the same name again replaces it");
        { std::ofstream bad(dir / "broken.anvmat", std::ios::binary); bad << "not a material"; }
        std::vector<std::string> problems;
        const std::vector<Material> got = libraryMaterials(dir.string(), &problems);
        check(got.size() == 1 && got[0].name == worn.name && serializeMaterial(got[0]) == serializeMaterial(worn) && got[0].graph.links.size() == worn.graph.links.size() && got[0].preview == 2,
              "material library: read back as it was saved, nodes, links and preview shape, " + std::to_string(got.size()) + " read");
        check(problems.size() == 1 && problems[0].find("broken.anvmat") != std::string::npos, "material library: a file that doesn't read is named, not loaded");
        Material none;
        check(!parseMaterial("ANVIL\t2\n", none) && libraryMaterials((dir / "missing").string()).empty(), "material library: no material, no folder: nothing");
        std::filesystem::remove_all(dir, e);
    }
    painted.materials.push_back(glass);
    const std::string buttLeft = face(p, "butt1", "left"), buttRight = face(p, "butt1", "right");
    painted.faceMaterials[buttLeft] = "Glass";
    painted.materials.push_back(materialLibrary()[3]); // Inox: metallic, for checking the FBX in Blender
    painted.faceMaterials[face(p, "pad1", "back")] = "Inox";
    Part back;
    check(parseProject(serializeProject(painted), back, &err), "painted part saves and loads: " + err);
    const Material* g2 = findMaterial(back, "Glass");
    check(g2 && std::abs(g2->transparency - glass.transparency) < 1e-12 && std::abs(g2->ior - 1.5) < 1e-12 && std::abs(g2->roughness - glass.roughness) < 1e-12 && back.faceMaterials[buttLeft] == "Glass", "PBR values and face materials survive saving");
    Out paintedOut = make(back);
    std::string left, right;
    for (const auto& f : paintedOut.m.faces) { if (f.root == buttLeft) left = f.material.name; if (f.root == buttRight) right = f.material.name; }
    check(left == "Glass" && right == "Wood", "a painted face takes its own material, the face beside it its feature's: " + left + ", " + right);
    check(writeFbx(paintedOut.m, g_outDir + "/materials.fbx", &err), "materials FBX: " + err); // for tools/check_fbx.py
}

// Parts that once crashed or failed. Each must now either pass every check or be cleanly rejected.
// A cut made the kernel split a wrapping wall and its chamfer in two. The join between the pieces has a face on
// each side but is still only one surface, so it must count as a surface limit and stay hidden in the CAD view.
// The user's oil barrel: a revolve of lines, curves and grooves, with fillets round it. "Not a seam" on the rings
// between its faces lays them out as one strip (joinRings), instead of a stack of ring islands.
static void barrelRingsJoined() {
    std::puts("[G] Rings of a revolve joined into one strip");
    Part p;
    std::string err;
    check(loadProject("tests/parts/oil_barrel.anv", p, &err), "the barrel loads: " + err);
    // Its profile is open (a sheet with two open rims), so its volume means nothing and isn't checked.
    auto valid = [](const Out& o, const std::string& name) {
        char buf[200];
        std::snprintf(buf, sizeof buf, "%s: mesh %d, uvOverlap=%d islandOverlap=%d density=%.4f", name.c_str(), (int)o.m.ok, o.c.uvOverlaps, o.c.islandOverlaps, o.c.maxDensityError);
        check(o.m.ok && o.c.uvOverlaps == 0 && o.c.islandOverlaps == 0 && o.c.maxDensityError < 0.08, buf);
    };
    const Out before = make(p);
    valid(before, "barrel with its seams");
    for (const EdgeInfo& e : before.m.edges) if (!e.wallSeam && !e.open) p.edgeModes[e.key] = EdgeMode::NoSeam;
    const Out o = make(p);
    valid(o, "barrel with its rings joined");
    if (!o.m.ok) return;
    std::map<int, std::set<int>> islandsOf; // face -> its islands
    for (size_t t = 0; t < o.m.triFace.size(); ++t) islandsOf[o.m.triFace[t]].insert(o.m.triIsland[t]);
    int joined = 0, split = 0;
    for (const EdgeInfo& e : o.m.edges) {
        if (e.seam) continue;
        ++joined;
        int fa = -1, fb = -1; // a blend's root has " | " in it too: the key is "<a> | <b>" for two face roots
        for (size_t f = 0; f < o.m.faces.size(); ++f) {
            const std::string& r = o.m.faces[f].root;
            if (e.key.size() > r.size() + 3 && e.key.compare(0, r.size() + 3, r + " | ") == 0 && hasRoot(o, e.key.substr(r.size() + 3))) fa = (int)f;
            if (e.key.size() > r.size() + 3 && e.key.compare(e.key.size() - r.size() - 3, r.size() + 3, " | " + r) == 0 && hasRoot(o, e.key.substr(0, e.key.size() - r.size() - 3))) fb = (int)f;
        }
        if (fa < 0 || fb < 0 || islandsOf[fa] != islandsOf[fb] || islandsOf[fa].size() != 1) ++split;
    }
    // Baking: a texel on the game mesh's flat polygons is moved onto the true surface along its normal, within its
    // reach (kBakeMain); the gap to the surface must fit in it, or the ribs bake the polygons' facets as stripes.
    {
        const int size = 512;
        const std::vector<BakeTexel> texels = bakeTexels(o.m, size, [](int) { return 0; });
        std::map<int, Handle(Geom_Surface)> surfaces; // per mesh face
        for (size_t f = 0; f < o.m.faces.size(); ++f)
            for (const auto& bf : o.b.faces) if (bf.id == o.m.faces[f].id) surfaces[(int)f] = BRep_Tool::Surface(bf.face);
        int tested = 0, outside = 0, noReach = 0;
        double worst = 0;
        for (size_t i = 0; i < texels.size(); i += 97) {
            const BakeTexel& t = texels[i];
            if (!(t.reach > 0)) { ++noReach; continue; }
            // Which face: the texel's pixel lies in one of its triangles; find it by position on the mesh.
            int face = -1; double nearest = 1e300;
            for (size_t k = 0; k + 2 < o.m.idx.size(); k += 3) {
                double c[3] = {0, 0, 0};
                for (int j = 0; j < 3; ++j) for (int a = 0; a < 3; ++a) c[a] += o.m.verts[o.m.idx[k + j]].p[a] / 3;
                const double d = std::hypot(c[0] - t.p[0], c[1] - t.p[1], c[2] - t.p[2]);
                if (d < nearest) { nearest = d; face = o.m.triFace[k / 3]; }
            }
            auto s = surfaces.find(face);
            if (s == surfaces.end() || s->second.IsNull()) continue;
            GeomAPI_ProjectPointOnSurf proj(gp_Pnt(t.p[0], t.p[1], t.p[2]), s->second);
            if (!proj.NbPoints()) continue;
            ++tested;
            const double gap = proj.LowerDistance();
            worst = std::max(worst, gap / t.reach);
            if (gap > t.reach) ++outside;
        }
        char line[200];
        std::snprintf(line, sizeof line, "barrel bake: the true surface is within each texel's reach, %d of %d outside, %d with none, worst gap %.3f of the reach",
                      outside, tested, noReach, worst);
        check(tested > 100 && outside == 0 && noReach == 0, line);
    }
    if (const char* out = std::getenv("ANVIL_BARREL")) { // the joined part, to export and look at in Blender
        std::printf("issues: %s\n", issuesText(o).c_str());
        if (std::string(out).size() > 4) saveProject(p, out);
    }
    char buf[200];
    std::snprintf(buf, sizeof buf, "rings joined: %d edges no longer seams, %d of them between faces on different islands; islands %zu, before %zu",
                  joined, split, o.m.islands.size(), before.m.islands.size());
    check(joined >= 10 && split == 0 && o.m.islands.size() + 10 <= before.m.islands.size(), buf);
    // Across the strip each triangle keeps its real length times radius / mean radius: within 5% on this barrel.
    double worst = 0;
    for (size_t t = 0; t < o.m.triFace.size(); ++t)
        for (int k = 0; k < 3; ++k) {
            const Vert& a = o.m.verts[o.m.idx[t * 3 + k]]; const Vert& b = o.m.verts[o.m.idx[t * 3 + (k + 1) % 3]];
            const double l3 = std::sqrt((a.p[0] - b.p[0]) * (a.p[0] - b.p[0]) + (a.p[1] - b.p[1]) * (a.p[1] - b.p[1]) + (a.p[2] - b.p[2]) * (a.p[2] - b.p[2]));
            if (l3 > 1e-3) worst = std::max(worst, std::abs(std::hypot(a.flat[0] - b.flat[0], a.flat[1] - b.flat[1]) / l3 - 1));
        }
    std::snprintf(buf, sizeof buf, "the joined strip's lengths are off by %.3f at most", worst);
    check(worst < 0.06, buf);
}

static void splitWallLimits() {
    std::puts("[G] Surface limits of split walls");
    Part p;
    std::string err;
    check(loadProject("tests/parts/chamfer_cut_split_wall.anv", p, &err), "split wall part loads: " + err);
    p.rollback = 6; // up to the cut, before the pattern
    Out o = make(p);
    healthy(o, "split wall part");
    bool split = false;
    for (const auto& f : o.m.faces) if (f.id.size() > 3 && f.id.compare(f.id.size() - 3, 3, "/s1") == 0 && f.id.rfind("chamfer1/", 0) == 0) split = true;
    check(split, "the cut splits the chamfer into pieces");
    int limits = 0, wrong = 0;
    for (const auto& e : o.m.edges) {
        const size_t half = (e.key.size() - 3) / 2;
        const bool sameRoot = e.key.size() > 3 && e.key.compare(0, half, e.key, half + 3, std::string::npos) == 0 && e.key.compare(half, 3, " | ") == 0;
        if (sameRoot) ++limits;
        if (sameRoot != e.wallSeam) ++wrong;
    }
    check(limits >= 2 && wrong == 0, "every edge with one surface on both sides is a limit, and no other is: " + std::to_string(limits) + " limits, " + std::to_string(wrong) + " wrong");

    // The same part with its circular pattern: copied faces must keep the orientation they have in their solid,
    // or the mesher winds them backwards. Four more copies, so five times the volume.
    Part all;
    check(loadProject("tests/parts/chamfer_cut_split_wall.anv", all, &err), "patterned part loads: " + err);
    all.rollback = -1;
    Out patterned = make(all);
    healthy(patterned, "patterned part");
    check(patterned.c.flippedEdges == 0, "pattern copies have no flipped edges, got " + std::to_string(patterned.c.flippedEdges));
    check(writeFbx(patterned.m, g_outDir + "/pattern_copies.fbx", &err), "pattern copies FBX: " + err); // for tools/check_fbx.py
    check(std::abs(patterned.c.volume - 5 * o.c.volume) < 1e-3 * o.c.volume, "five bodies have five times the volume: " + std::to_string(patterned.c.volume) + " against " + std::to_string(o.c.volume));
}

// A door frame swept round square corners, with a 5 mm chamfer along two of its edges. Each flat side that turns the
// corner came in three coplanar pieces, and the kernel refused a chamfer there at any size (a fillet worked).
static void chamferMitredSweep() {
    std::puts("[G] Chamfer round a mitered sweep's corners");
    Part p;
    std::string err;
    check(loadProject("tests/parts/chamfer_mitred_sweep.anv", p, &err), "mitered sweep loads: " + err);
    Part plain = p;
    plain.features.pop_back();
    const Out before = make(plain), after = make(p);
    healthy(before, "mitered sweep");
    healthy(after, "chamfered mitered sweep");
    int strips = 0;
    for (const auto& f : after.m.faces) if (f.id.rfind("chamfer3/sweep1/", 0) == 0) ++strips;
    check(strips == 6, "two edges along three legs give six chamfer faces, got " + std::to_string(strips));
    const double cut = before.c.volume - after.c.volume; // 12.5 mm2 along each edge, about 6.5 m long
    check(cut > 1.4e-4 && cut < 1.9e-4, "the chamfers take the right volume: " + std::to_string(cut * 1e6) + " cm3");
}

// Axis features, and revolves and patterns turning around an axis from outside their sketch.
// Extrude ends: up to vertex, up to surface (flat, curved, several) and up to body, each with the end offset.
static void upToTests() {
    std::puts("[U] Extrude up to vertex, surface and body");
    auto volume = [](const Build& b) { GProp_GProps g; if (!b.shape.IsNull()) BRepGProp::VolumeProperties(b.shape, g); return g.Mass(); };
    auto ref = [](PlaneRef::Type t, const std::string& key) { PlaneRef r; r.type = t; r.key = key; return r; };
    // A 4 x 4 x 1 slab on XY, another from z 3 to 4, and a 0.4 x 0.4 post standing on the first that goes up to the second.
    auto twoSlabs = [](Part& p) {
        prim(p, "cube1", Shape::Block, Op::Base, 0, 0, 0, 4, 4, 1);
        prim(p, "cube2", Shape::Block, Op::Union, 0, 0, 3, 4, 4, 1);
    };
    Part base;
    twoSlabs(base);
    const double v0 = volume(rebuild(base));
    struct Case { const char* name; int end; double offset; double want; };
    for (const Case& c : {Case{"up to surface", Feature::EndUpToSurface, 0, 0.32}, Case{"up to surface, 0.5 short", Feature::EndUpToSurface, -0.5, 0.24},
                          Case{"up to body", Feature::EndUpToBody, 0, 0.32}, Case{"up to body, 0.5 short", Feature::EndUpToBody, -0.5, 0.24},
                          Case{"up to vertex", Feature::EndReference, 0, 0.32}, Case{"up to vertex, 0.5 short", Feature::EndReference, -0.5, 0.24}}) {
        Part p;
        twoSlabs(p);
        Feature& post = prim(p, "cube3", Shape::Block, Op::Union, 0, 0, 1, 0.4, 0.4, 1);
        post.endType = c.end;
        post.endOffset = c.offset;
        if (c.end == Feature::EndUpToSurface) post.planeRefs = {ref(PlaneRef::Face, face(p, "cube2", "bottom"))};
        if (c.end == Feature::EndUpToBody) post.planeRefs = {ref(PlaneRef::Face, face(p, "cube2", "top"))};
        if (c.end == Feature::EndReference) {
            PlaneRef r = ref(PlaneRef::Point, edgeKey(face(p, "cube2", "bottom"), face(p, "cube2", "front")));
            r.hint[0] = -2; r.hint[1] = -2; r.hint[2] = 3;
            post.planeRefs = {r};
        }
        Out o = make(p);
        healthy(o, c.name);
        const double got = volume(o.b) - v0;
        check(std::abs(got - c.want) < 1e-6, std::string(c.name) + ": the post adds " + std::to_string(got) + ", expected " + std::to_string(c.want) + " " + issuesText(o));
        Part back;
        std::string err;
        check(parseProject(serializeProject(p), back, &err) && serializeProject(back) == serializeProject(p), std::string(c.name) + " saves and loads: " + err);
    }
    {
        // Up to a curved surface: a cylinder lying along Y over the slab, its underside at z 3. The post's top follows it,
        // so it's a little over 2 high (not flat at the face's middle, which would be 4).
        Part p;
        prim(p, "cube1", Shape::Block, Op::Base, 0, 0, 0, 4, 4, 1);
        prim(p, "cyl", Shape::Cylinder, Op::Union, 0, 2, 4, 1, 4, 1, 90);
        const double vc = volume(rebuild(p));
        Feature& post = prim(p, "cube3", Shape::Block, Op::Union, 0, 0, 1, 0.4, 0.4, 1);
        post.endType = Feature::EndUpToSurface;
        post.planeRefs = {ref(PlaneRef::Face, face(p, "cyl", "wall"))};
        Out o = make(p);
        healthy(o, "up to a curved surface");
        const double got = volume(o.b) - vc;
        check(got > 0.32 - 1e-6 && got < 0.16 * (2 + 0.0203), "up to a curved surface: the post adds " + std::to_string(got) + ", expected just over 0.32 " + issuesText(o));
    }
    {
        // Two surfaces at different heights: a post as wide as the gap between two slabs' bottoms stops at each in turn.
        Part p;
        prim(p, "cube1", Shape::Block, Op::Base, 0, 0, 0, 4, 4, 1);
        prim(p, "cube2", Shape::Block, Op::Union, -1, 0, 3, 2, 4, 1); // x -2..0, bottom at 3
        prim(p, "cube4", Shape::Block, Op::Union, 1, 0, 4.5, 2, 4, 1);  // x 0..2, bottom at 4.5, clear of the other's edge
        const double vs = volume(rebuild(p));
        Feature& post = prim(p, "cube3", Shape::Block, Op::Union, 0, 0, 1, 1, 0.4, 1); // x -0.5..0.5
        post.endType = Feature::EndUpToSurface;
        post.planeRefs = {ref(PlaneRef::Face, face(p, "cube2", "bottom")), ref(PlaneRef::Face, face(p, "cube4", "bottom"))};
        Out o = make(p);
        healthy(o, "up to two surfaces");
        const double got = volume(o.b) - vs, want = 0.5 * 0.4 * 2 + 0.5 * 0.4 * 3.5;
        check(std::abs(got - want) < 1e-6, "up to two surfaces: the post adds " + std::to_string(got) + ", expected " + std::to_string(want) + " " + issuesText(o));
    }
    {
        // Symmetric: only the slab or cylinder above is there, and the post, starting at z 1, does the same below.
        auto measure = [&](const Part& p, const std::string& name, double& v, gp_XYZ& moment) {
            Out o = make(p);
            healthy(o, name);
            GProp_GProps g;
            if (!o.b.shape.IsNull()) BRepGProp::VolumeProperties(o.b.shape, g);
            v = g.Mass(); moment = g.CentreOfMass().XYZ() * g.Mass();
            return issuesText(o);
        };
        struct Case { const char* name; int end; bool round, draft, slanted; double offset, want; };
        for (const Case& c : {Case{"symmetric up to a face", Feature::EndUpToSurface, false, false, false, 0, 0.64}, Case{"symmetric up to a face, 0.5 short", Feature::EndUpToSurface, false, false, false, -0.5, 0.48},
                              Case{"symmetric up to a body", Feature::EndUpToBody, false, false, false, 0, 0.64}, Case{"symmetric up to a vertex", Feature::EndReference, false, false, false, 0, 0.64},
                              Case{"symmetric up to a face, drafted", Feature::EndUpToSurface, false, true, false, 0, 0}, Case{"symmetric up to a curved face", Feature::EndUpToSurface, true, false, false, 0, 0},
                              Case{"symmetric up to a round body", Feature::EndUpToBody, true, false, false, 0, 0},
                              Case{"symmetric up to next", Feature::EndUpToNext, false, false, false, 0, 0.64}, Case{"symmetric up to a round next", Feature::EndUpToNext, true, false, false, 0, 0}, Case{"symmetric up to a curved face, along a slanted direction", Feature::EndUpToSurface, true, false, true, 0, 0}}) {
            Part p;
            const std::string target = c.round ? "cyl" : "slab";
            if (c.round) prim(p, "cyl", Shape::Cylinder, Op::Base, 0, 2, 4, 1, 4, 1, 90);
            else prim(p, "slab", Shape::Block, Op::Base, 0, 0, 3, 4, 4, 1);
            double v0 = 0, one = 0, two = 0;
            gp_XYZ m0, m1, m2;
            measure(p, std::string(c.name) + ", before", v0, m0);
            const double x = c.slanted ? -1.6 : 0;
            Feature& post = prim(p, "post", Shape::Block, Op::Union, x, 0, 1, 0.4, 0.4, 1);
            post.endType = c.end; post.endOffset = c.offset; post.draftOn = c.draft;
            PlaneRef r = ref(PlaneRef::Face, face(p, target, c.round ? "wall" : "bottom"));
            if (c.end == Feature::EndReference) {
                r = ref(PlaneRef::Point, edgeKey(face(p, target, "bottom"), face(p, target, "front")));
                r.hint[0] = -2; r.hint[1] = -2; r.hint[2] = 3;
            }
            post.planeRefs = {r};
            if (c.slanted) {
                Sketch path;
                path.id = "path"; path.plane = 1;
                skAddLine(path, skAddPoint(path, 0, 0), skAddPoint(path, 3, 4));
                p.sketches.push_back(path);
                for (const SkPoint& q : path.points) post.dirRefs.push_back(ref(PlaneRef::Point, kSketchPointPrefix + std::string("path|") + std::to_string(q.id)));
            }
            measure(p, std::string(c.name) + ", one side", one, m1);
            post.mirrorEnd = true;
            const std::string said = measure(p, c.name, two, m2);
            const double added = two - v0;
            const gp_XYZ middle = (m2 - m0) / added, first = (m1 - m0) / (one - v0);
            // The other side is the first carried back across z 1 along the extrude, so both together balance on that level.
            const gp_XYZ want = first - gp_XYZ(c.slanted ? 0.75 : 0, 0, 1) * (first.Z() - 1);
            check(one - v0 > 0.1 && std::abs(added - 2 * (one - v0)) < 1e-6 && (c.want == 0 || std::abs(added - c.want) < 1e-6) && (middle - want).Modulus() < 1e-6,
                  std::string(c.name) + ": one side adds " + std::to_string(one - v0) + ", both " + std::to_string(added) + ", middle at " + std::to_string(middle.X()) + " " + std::to_string(middle.Y()) + " " + std::to_string(middle.Z()) + " " + said);
            Part back;
            std::string err;
            check(parseProject(serializeProject(p), back, &err) && serializeProject(back) == serializeProject(p) && findFeature(back, "post")->mirrorEnd, std::string(c.name) + " saves and loads: " + err);
        }
    }
    for (bool knitted : {false, true}) {
        // Up to a surface body: a roof over the slab, of two slopes meeting along Y at z 4 and down to z 3 at x -2 and 2,
        // as one surface or as two knitted together. Its whole surface counts whichever slope is picked.
        Part p;
        prim(p, "cube1", Shape::Block, Op::Base, 0, 0, 0, 4, 4, 1);
        auto slope = [&](const std::string& id, std::vector<SkPoint> points) {
            Sketch s;
            s.id = id + "_sketch"; s.plane = 1; s.points = points;
            for (size_t i = 1; i < points.size(); ++i) { SkEntity l; l.id = 10 + (int)i; l.p0 = points[i - 1].id; l.p1 = points[i].id; s.entities.push_back(l); }
            s.nextId = 100;
            p.sketches.push_back(s);
            Feature f; f.id = id; f.kind = Kind::Extrude; f.op = Op::NewBody; f.surface = true; f.sketch = s.id; f.c = 4; f.endType = Feature::EndMidPlane;
            p.features.push_back(f);
        };
        if (knitted) {
            slope("roof1", {{1, -2, 3}, {2, 0, 4}});
            slope("roof2", {{1, 0, 4}, {2, 2, 3}});
            Feature k; k.id = "knit1"; k.kind = Kind::Knit; k.op = Op::NewBody; k.tolerance = 1e-5;
            const Build two = rebuild(p);
            for (const FaceRec& r : two.faces) if (r.root.rfind("roof", 0) == 0) k.surfaceFaces.push_back(r.root);
            p.features.push_back(k);
        } else slope("roof1", {{1, -2, 3}, {2, 0, 4}, {3, 2, 3}});
        const Build under = rebuild(p);
        std::string picked;
        for (const FaceRec& r : under.faces) if (r.root.rfind("cube1", 0) != 0) picked = r.root;
        check(under.ok && !picked.empty(), "the roof builds: " + under.error);
        auto solidsOnly = [](const Build& b) { GProp_GProps g; if (!b.shape.IsNull()) BRepGProp::VolumeProperties(b.shape, g, true); return g.Mass(); }; // the roof is open and has no volume
        const double vs = solidsOnly(under);
        const std::string as = knitted ? " of a knitted surface" : " of a surface body";
        for (int end : {(int)Feature::EndUpToSurface, (int)Feature::EndUpToBody})
            for (double offset : {0.0, -0.5}) {
                Part q = p;
                Feature& post = prim(q, "cube3", Shape::Block, Op::Union, 0, 0, 1, 0.4, 0.4, 1);
                post.endType = end;
                post.endOffset = offset;
                post.planeRefs = {ref(PlaneRef::Face, picked)};
                const std::string what = (end == Feature::EndUpToBody ? "up to body" : "up to one face") + as;
                const Out o = make(q);
                const double got = solidsOnly(o.b) - vs, want = 0.16 * (2.95 + offset);
                check(o.b.ok && std::abs(got - want) < 1e-6, what + ": the post adds " + std::to_string(got) + ", expected " + std::to_string(want) + " " + issuesText(o));
                // The same post as a surface: its four walls stop there too.
                Feature& wall = q.features.back();
                wall.surface = true;
                wall.op = Op::NewBody;
                const Out w = make(q);
                double area = 0;
                for (const FaceRec& r : w.b.faces) if (r.feature == "cube3") { GProp_GProps g; BRepGProp::SurfaceProperties(r.face, g); area += std::abs(g.Mass()); }
                const double walls = 0.8 * (2.9 + offset) + 0.8 * (2.95 + offset);
                check(w.b.ok && std::abs(area - walls) < 1e-6, "an extruded surface " + what + ": area " + std::to_string(area) + ", expected " + std::to_string(walls) + " " + issuesText(w));
            }
    }
    {
        // Files from before the offset had its own field: Up to a reference kept it in the depth, and a face there is Up to surface now.
        Part p;
        twoSlabs(p);
        Feature& post = prim(p, "cube3", Shape::Block, Op::Union, 0, 0, 1, 0.4, 0.4, 1);
        post.endType = Feature::EndReference;
        post.c = -0.5;
        post.planeRefs = {ref(PlaneRef::Face, face(p, "cube2", "bottom"))};
        std::string text = serializeProject(p), old;
        std::istringstream lines(text);
        for (std::string line; std::getline(lines, line);) if (line.rfind("endoffset\t", 0) != 0) old += line + "\n";
        Part back;
        std::string err;
        check(parseProject(old, back, &err), "an older up-to-a-reference file loads: " + err);
        const Feature* f = findFeature(back, "cube3");
        check(f && f->endType == Feature::EndUpToSurface && std::abs(f->endOffset + 0.5) < 1e-12, "an older up-to-a-reference face becomes Up to surface, its offset kept");
        Out o = make(back);
        check(o.b.ok && std::abs(volume(o.b) - v0 - 0.24) < 1e-6, "an older up-to-a-reference file builds the same: " + std::to_string(volume(o.b) - v0));
    }
}

// Surface bodies, as SolidWorks' Surfaces tab: swept from open or closed curves, then thickened, knit and offset.
static void surfaceTests() {
    std::puts("[U] Surfaces");
    const double pi = 3.14159265358979323846;
    auto area = [](const Out& o, const std::string& prefix) {
        double s = 0;
        for (const FaceRec& r : o.b.faces) if (r.root.rfind(prefix, 0) == 0) { GProp_GProps g; BRepGProp::SurfaceProperties(r.face, g); s += g.Mass(); }
        return s;
    };
    auto solidVolume = [](const Out& o) {
        TopoDS_Shape solids, sheets; std::vector<FaceRec> a, b;
        splitBodies(o.b.shape, o.b.faces, solids, a, sheets, b);
        GProp_GProps g;
        if (!solids.IsNull()) BRepGProp::VolumeProperties(solids, g);
        return g.Mass();
    };
    auto sheetCount = [](const Out& o) {
        TopoDS_Shape solids, sheets; std::vector<FaceRec> a, b;
        splitBodies(o.b.shape, o.b.faces, solids, a, sheets, b);
        return b.size();
    };
    // A surface's mesh: built, no holes other than its own open edges, which are there.
    auto meshed = [](const Out& o, const std::string& name, bool open) {
        if (!o.b.ok) { check(false, name + ": rebuild failed: " + o.b.error); return; }
        if (!o.m.ok) { check(false, name + ": mesh failed: " + issuesText(o)); return; }
        check(o.c.closed(), name + ": no holes or bad edges besides its open edges: open=" + std::to_string(o.c.openEdges) + " nonmanifold=" + std::to_string(o.c.nonManifoldEdges) + " flipped=" + std::to_string(o.c.flippedEdges));
        check(open == (o.c.boundaryEdges > 0), name + ": its open edges are " + (open ? "there" : "gone") + ", " + std::to_string(o.c.boundaryEdges) + " mesh edges");
        check(o.c.uvOverlaps == 0 && o.c.islandOverlaps == 0, name + ": no UV overlap");
        bool drawn = !open;
        for (const EdgeInfo& e : o.m.edges) if (e.open && !e.wallSeam) drawn = true;
        check(drawn, name + ": its open edges are real edges, not hidden seams");
    };
    auto line = [](Sketch& s, double x0, double y0, double x1, double y1) { return skAddLine(s, skAddPoint(s, x0, y0), skAddPoint(s, x1, y1)); };
    auto feature = [](const std::string& id, Kind k, const std::string& sketch, double c) { Feature f; f.id = id; f.kind = k; f.op = Op::NewBody; f.sketch = sketch; f.c = c; f.surface = true; return f; };
    auto sketchOn = [](const std::string& id, int plane, double offset = 0) { Sketch s; s.id = id; s.plane = plane; s.offset = offset; return s; };
    {
        // An open L, 2 along and 1 up, extruded 3: two faces named after their lines, area 9.
        Part p;
        Sketch s = sketchOn("sketch1", 0);
        const int a = line(s, 0, 0, 2, 0), b = line(s, 2, 0, 2, 1);
        p.sketches = {s};
        p.features = {feature("extrude1", Kind::Extrude, "sketch1", 3)};
        Out o = make(p);
        meshed(o, "surface extrude of an open L", true);
        check(std::abs(area(o, "extrude1/side/e" + std::to_string(a)) - 6) < 1e-9 && std::abs(area(o, "extrude1/side/e" + std::to_string(b)) - 3) < 1e-9,
              "surface extrude: its faces are named after their lines, areas " + std::to_string(area(o, "extrude1")));
        check(sheetCount(o) == 2 && solidVolume(o) == 0, "surface extrude: a surface body with no solid");
        check(featureName(p, p.features[0]) == "SurfaceExtrude1", "surface extrude: named SurfaceExtrude1, got " + featureName(p, p.features[0]));
        p.features[0].endType = Feature::EndMidPlane;
        Out mid = make(p);
        double lo = 1e9, hi = -1e9;
        for (const Vert& v : mid.m.verts) { lo = std::min(lo, v.p[2]); hi = std::max(hi, v.p[2]); }
        check(mid.b.ok && std::abs(lo + 1.5) < 1e-6 && std::abs(hi - 1.5) < 1e-6, "surface extrude, mid plane: from -1.5 to 1.5, got " + std::to_string(lo) + " to " + std::to_string(hi));
        Part back;
        std::string err;
        check(parseProject(serializeProject(p), back, &err) && serializeProject(back) == serializeProject(p) && back.features[0].surface, "surface extrude saves and loads: " + err);
    }
    {
        // A strip 2 wide between two slanted walls, going both ways from its line: each side ends on its wall.
        Part p;
        Sketch walls = sketchOn("sketch1", 0), s = sketchOn("sketch2", 1);
        const int far = line(walls, -3, 3, 3, 4), close = line(walls, -3, -2, 3, -4);
        line(s, -1, 0, 1, 0);
        p.sketches = {walls, s};
        Feature w = feature("extrude1", Kind::Extrude, "sketch1", 4); w.endType = Feature::EndMidPlane;
        PlaneRef a, b; a.type = b.type = PlaneRef::Face; a.key = "extrude1/side/e" + std::to_string(far); b.key = "extrude1/side/e" + std::to_string(close);
        struct Case { const char* name; int end, end2; double x, area; bool warns; double depth = 1; };
        for (const Case& c : {Case{"up to surfaces", Feature::EndUpToSurface, Feature::EndUpToSurface, 0, 13, false}, Case{"up to bodies", Feature::EndUpToBody, Feature::EndUpToBody, 0, 13, false},
                              Case{"up to next", Feature::EndUpToNext, Feature::EndUpToNext, 0, 13, false}, Case{"a surface and a depth", Feature::EndUpToSurface, Feature::EndDistance, 0, 9, false},
                              Case{"a depth and a surface", Feature::EndDistance, Feature::EndUpToSurface, 0, 8, false, -1}, Case{"flat faces carried on past their edges", Feature::EndUpToSurface, Feature::EndUpToSurface, 3, 16, false},
                              Case{"bodies missed in part", Feature::EndUpToBody, Feature::EndUpToBody, 3, 4, true}}) {
            Feature f = feature("extrude2", Kind::Extrude, "sketch2", c.depth);
            f.side2 = true; f.c2 = 1; f.endType = c.end; f.end2Type = c.end2; f.planeRefs = {a}; f.planeRefs2 = {b};
            Part q = p;
            for (SkPoint& k : q.sketches[1].points) k.x += c.x;
            q.features = {w, f};
            Out o = make(q);
            const std::string name = std::string("a surface's two sides, ") + c.name;
            bool warned = false;
            for (const Issue& i : o.b.issues) warned = warned || i.sev == Issue::Warn;
            check(o.b.ok && o.m.ok && std::abs(area(o, "extrude2") - c.area) < 1e-6 && sheetCount(o) == 3 && warned == c.warns, name + ": one face of area " + std::to_string(c.area) + ", got " + std::to_string(area(o, "extrude2")) + " in " + std::to_string(sheetCount(o) - 2) + " " + o.b.error + issuesText(o));
        }
    }
    {
        // The same strip with only the far wall there: Symmetric mirrors its slant to the other side.
        Part p;
        Sketch walls = sketchOn("sketch1", 0), s = sketchOn("sketch2", 1);
        const int far = line(walls, -3, 3, 3, 4);
        line(s, -1, 0, 1, 0);
        Feature w = feature("extrude1", Kind::Extrude, "sketch1", 4); w.endType = Feature::EndMidPlane;
        PlaneRef a; a.type = PlaneRef::Face; a.key = "extrude1/side/e" + std::to_string(far);
        struct Case { const char* name; int end; double x, area; bool warns; };
        for (const Case& c : {Case{"a face", Feature::EndUpToSurface, 0, 14, false}, Case{"a body", Feature::EndUpToBody, 0, 14, false}, Case{"next", Feature::EndUpToNext, 0, 14, false},
                              Case{"a flat face carried on past its edges", Feature::EndUpToSurface, 3, 16, false}, Case{"a body missed in part", Feature::EndUpToBody, 3, 4, true}}) {
            Feature f = feature("extrude2", Kind::Extrude, "sketch2", 1);
            f.endType = c.end; f.planeRefs = {a}; f.mirrorEnd = true;
            Part q;
            q.sketches = {walls, s};
            for (SkPoint& k : q.sketches[1].points) k.x += c.x;
            q.features = {w, f};
            Out o = make(q);
            int warned = 0;
            for (const Issue& i : o.b.issues) warned += i.sev == Issue::Warn;
            check(o.b.ok && o.m.ok && std::abs(area(o, "extrude2") - c.area) < 1e-6 && sheetCount(o) == 2 && warned == (c.warns ? 1 : 0),
                  std::string("a surface, symmetric up to ") + c.name + ": area " + std::to_string(c.area) + ", got " + std::to_string(area(o, "extrude2")) + " " + o.b.error + issuesText(o));
        }
    }
    {
        // The user's windmill: eight L bars between two leaning beams. A mirrored beam comes with the surfaces its wall was
        // made with, and the bars' two sides stop on the beam and on its mirror image.
        Part p;
        std::string err;
        check(loadProject("tests/parts/windmill_bars.anv", p, &err), "windmill: loads: " + err);
        const std::string mirrored = "mirror1/1/sweep2/side1/e6/thin";
        PlaneRef k; k.type = PlaneRef::Face; k.key = mirrored;
        for (Feature& f : p.features) if (f.id == "extrude2") f.planeRefs2 = {k};
        Out o = make(p);
        check(o.b.ok && hasRoot(o, mirrored) && hasRoot(o, "sweep2/side1/e6/thin"), "windmill: the mirrored beam has its surface, and the first keeps its own: " + o.b.error);
        TopoDS_Compound beams, bars;
        BRep_Builder bb;
        bb.MakeCompound(beams); bb.MakeCompound(bars);
        int walls = 0;
        for (const FaceRec& r : o.b.faces) {
            if (r.root.rfind("sweep2/side1/", 0) == 0 || r.root.rfind("mirror1/1/sweep2/side1/", 0) == 0) bb.Add(beams, r.face);
            if (r.root.rfind("extrude2/", 0) == 0) { bb.Add(bars, r.face); ++walls; }
        }
        double off = 0, low = 1e9, high = -1e9;
        for (TopExp_Explorer v(bars, TopAbs_VERTEX); v.More(); v.Next()) {
            BRepExtrema_DistShapeShape d(v.Current(), beams); // one bar is 0.37 mm past the beam's edge: it stops on its plane there
            off = std::max(off, d.IsDone() ? d.Value() : 1e9);
            const double y = BRep_Tool::Pnt(TopoDS::Vertex(v.Current())).Y();
            low = std::min(low, y); high = std::max(high, y);
        }
        bool warned = false;
        for (const Issue& i : o.b.issues) warned = warned || (i.sev == Issue::Warn && i.msg.rfind("extrude2", 0) == 0);
        check(walls == 16 && off < 0.0005 && low < -0.5 && high > 0.5 && !warned && solidVolume(o) > 0, "windmill: the bars' corners all lie on the beams, solid volume " + std::to_string(solidVolume(o)) + ", " + std::to_string(walls) + " walls, off by " + std::to_string(off) + ", from " + std::to_string(low) + " to " + std::to_string(high) + " " + issuesText(o));
        // The beam's surface picked as the body to mirror, alone.
        Part q = p;
        for (Feature& f : q.features) if (f.id == "mirror1") f.patternBodies = {"sweep2/side1/e6/thin"};
        q.features.resize(std::find_if(q.features.begin(), q.features.end(), [](const Feature& f) { return f.id == "mirror1"; }) - q.features.begin() + 1);
        Out m = make(q);
        check(m.b.ok && hasRoot(m, mirrored) && !hasRoot(m, "mirror1/1/sweep2/side/e6/thin") && hasRoot(m, "sweep2/side1/e6/thin"), "windmill: a surface body mirrors on its own: " + m.b.error + issuesText(m));
    }
    {
        // A closed rectangle with its ends capped: a closed surface, six faces, no open edges.
        Part p;
        Sketch s = sketchOn("sketch1", 0);
        skAddRectangle(s, 0, 0, 2, 1);
        p.sketches = {s};
        Feature f = feature("extrude1", Kind::Extrude, "sketch1", 1);
        f.capEnds = true;
        p.features = {f};
        Out o = make(p);
        meshed(o, "capped surface extrude", false);
        check(o.b.faces.size() == 6 && hasRoot(o, "extrude1/start") && hasRoot(o, "extrude1/end") && std::abs(area(o, "extrude1") - 10) < 1e-9, "capped surface extrude: six faces, area 10");
    }
    {
        // A line 2 tall, 1 from a construction axis, turned all the way: a cylinder's wall, area 4 pi.
        Part p;
        Sketch s = sketchOn("sketch1", 1);
        const int axis = line(s, 0, 0, 0, 2);
        for (SkEntity& e : s.entities) if (e.id == axis) e.construction = true;
        line(s, 1, 0, 1, 2);
        p.sketches = {s};
        Feature f = feature("revolve1", Kind::Revolve, "sketch1", 0);
        f.a = 360; f.axis = axis;
        p.features = {f};
        Out o = make(p);
        meshed(o, "surface revolve", true);
        check(std::abs(area(o, "revolve1") - 4 * pi) < 1e-6, "surface revolve: a cylinder's wall of area 4 pi, got " + std::to_string(area(o, "revolve1")));
        // Offset outward or inward by 0.5: a wall of radius 1.5 or 0.5, named after the face it comes from.
        Feature off; off.id = "offsetsurface1"; off.kind = Kind::OffsetSurface; off.op = Op::NewBody; off.c = 0.5;
        for (const FaceRec& r : o.b.faces) off.surfaceFaces.push_back(r.root);
        p.features.push_back(off);
        Out oo = make(p);
        meshed(oo, "offset surface", true);
        const double got = area(oo, "offsetsurface1/");
        check(std::abs(got - 6 * pi) < 1e-4 || std::abs(got - 2 * pi) < 1e-4, "offset surface: radius 1.5 or 0.5, area " + std::to_string(got));
        check(hasRoot(oo, "offsetsurface1/" + o.b.faces[0].root) && hasRoot(oo, o.b.faces[0].root), "offset surface: named after its face, which stays");
        p.features.back().flipNormal = true;
        Out flipped = make(p);
        check(flipped.b.ok && std::abs(area(flipped, "offsetsurface1/") + got - 8 * pi) < 1e-4, "offset surface reversed: the other side, area " + std::to_string(area(flipped, "offsetsurface1/")));
        p.features.back().c = 0;
        Out copy = make(p);
        check(copy.b.ok && std::abs(area(copy, "offsetsurface1/") - 4 * pi) < 1e-6, "offset surface of 0 is a copy");
    }
    {
        // A line across the sweep's path: a flat strip 1 by 3.
        Part p;
        Sketch prof = sketchOn("sketch1", 1); // XZ: a line along x
        line(prof, 0, 0, 1, 0);
        Sketch path = sketchOn("sketch2", 0);  // XY: along y
        line(path, 0, 0, 0, 3);
        p.sketches = {prof, path};
        Feature f = feature("sweep1", Kind::Sweep, "sketch1", 0);
        f.path = "sketch2";
        p.features = {f};
        Out o = make(p);
        meshed(o, "surface sweep", true);
        check(std::abs(area(o, "sweep1") - 3) < 1e-6, "surface sweep: a strip of area 3, got " + std::to_string(area(o, "sweep1")));
    }
    {
        // A sharp corner in the surface sweep's path: a strip 1 high, 3 along y then 3 along x, mitered: area 6.
        Part p;
        Sketch prof = sketchOn("sketch1", 1); // XZ: a line straight up, square to the bend
        line(prof, 0, -0.5, 0, 0.5);
        Sketch path = sketchOn("sketch2", 0);
        const int a = skAddPoint(path, 0, 0), corner = skAddPoint(path, 0, 3), b = skAddPoint(path, 3, 3);
        skAddLine(path, a, corner);
        skAddLine(path, corner, b);
        p.sketches = {prof, path};
        Feature f = feature("sweep1", Kind::Sweep, "sketch1", 0);
        f.path = "sketch2";
        p.features = {f};
        Out o = make(p);
        meshed(o, "surface sweep round a sharp corner", true);
        check(std::abs(area(o, "sweep1") - 6) < 1e-6, "surface sweep round a sharp corner: area 6, got " + std::to_string(area(o, "sweep1")));
    }
    {
        // Two lines 2 apart, lofted: a flat strip 1 by 2.
        Part p;
        Sketch a = sketchOn("sketch1", 0);
        line(a, 0, 0, 1, 0);
        Sketch b = sketchOn("sketch2", 0, 2);
        line(b, 0, 0, 1, 0);
        p.sketches = {a, b};
        Feature f = feature("loft1", Kind::Loft, "", 0);
        f.sections = {"sketch1", "sketch2"};
        p.features = {f};
        Out o = make(p);
        meshed(o, "surface loft", true);
        check(std::abs(area(o, "loft1") - 2) < 1e-6, "surface loft: a strip of area 2, got " + std::to_string(area(o, "loft1")));
    }
    {
        // A strip 2 by 3 thickened 0.5: volume 3, the surface used up, its face's name on the solid's side at the surface.
        for (int side = 0; side < 3; ++side) {
            Part p;
            Sketch s = sketchOn("sketch1", 0);
            const int a = line(s, 0, 0, 2, 0);
            p.sketches = {s};
            Feature t; t.id = "thicken1"; t.kind = Kind::Thicken; t.op = Op::NewBody; t.thickness = 0.5; t.thinSide = side;
            const std::string root = "extrude1/side/e" + std::to_string(a);
            t.surfaceFaces = {root};
            p.features = {feature("extrude1", Kind::Extrude, "sketch1", 3), t};
            Out o = make(p);
            const std::string name = "thicken side " + std::to_string(side + 1);
            healthy(o, name);
            check(std::abs(solidVolume(o) - 3) < 1e-6 && sheetCount(o) == 0, name + ": volume 3 and the surface used up, got " + std::to_string(solidVolume(o)));
            check(hasRoot(o, root) && hasRoot(o, "thicken1/" + root + "/offset") && hasRoot(o, "thicken1/" + root + "/wall1"), name + ": named from the surface's face");
            Part back;
            std::string err;
            check(parseProject(serializeProject(p), back, &err) && serializeProject(back) == serializeProject(p), name + ": saves and loads: " + err);
        }
    }
    {
        // Thicken keeping its surface: the same solid, the surface beside it under its own names.
        for (int side = 0; side < 3; ++side) {
            Part p;
            Sketch s = sketchOn("sketch1", 0);
            const int a = line(s, 0, 0, 2, 0);
            p.sketches = {s};
            Feature t; t.id = "thicken1"; t.kind = Kind::Thicken; t.op = Op::NewBody; t.thickness = 0.5; t.thinSide = side; t.keepSurfaces = true;
            const std::string root = "extrude1/side/e" + std::to_string(a);
            t.surfaceFaces = {root};
            p.features = {feature("extrude1", Kind::Extrude, "sketch1", 3), t};
            Out o = make(p);
            const std::string name = "thicken keeping its surface, side " + std::to_string(side + 1);
            check(o.b.ok && o.m.ok && std::abs(solidVolume(o) - 3) < 1e-6 && sheetCount(o) == 1, name + ": volume 3 and the surface stays, got " + std::to_string(solidVolume(o)) + ", " + std::to_string(sheetCount(o)) + " " + o.b.error);
            check(o.c.closed(), name + ": the surface lying on the solid isn't taken for a bad edge");
            check(hasRoot(o, root) && hasRoot(o, "thicken1/" + root) && hasRoot(o, "thicken1/" + root + "/offset"), name + ": the surface keeps its name, the solid's side has its own");
        }
        // A closed one filled: a ball's skin, kept beside the ball.
        Part p;
        Sketch s = sketchOn("sketch1", 0);
        const int c = skAddPoint(s, 0, 0), from = skAddPoint(s, 0, -1), to = skAddPoint(s, 0, 1);
        SkEntity arc; arc.id = 900; arc.type = SkType::Arc; arc.p0 = c; arc.p1 = from; arc.p2 = to; arc.r = 1;
        s.entities.push_back(arc);
        SkEntity axis; axis.id = 901; axis.type = SkType::Line; axis.p0 = from; axis.p1 = to; axis.construction = true;
        s.entities.push_back(axis);
        p.sketches = {s};
        Feature r = feature("revolve1", Kind::Revolve, "sketch1", 1); r.a = 360; r.axis = 901;
        Feature t; t.id = "thicken1"; t.kind = Kind::Thicken; t.op = Op::NewBody; t.thickness = 0.1; t.makeSolid = true; t.keepSurfaces = true;
        t.surfaceFaces = {"revolve1/side/e900"};
        p.features = {r, t};
        Out o = make(p);
        check(o.b.ok && std::abs(solidVolume(o) - 4 * pi / 3) < 1e-5 && sheetCount(o) == 1 && hasRoot(o, "revolve1/side/e900") && hasRoot(o, "thicken1/revolve1/side/e900"),
              "thicken filling a closed surface it keeps: the ball and its skin, got " + std::to_string(solidVolume(o)) + ", " + std::to_string(sheetCount(o)) + " " + o.b.error + " " + issuesText(o));
    }
    {
        // Split Line with a surface: what cuts and what's cut are each kept or used up.
        for (int variant = 0; variant < 5; ++variant) {
            const bool keep = variant == 2 || variant == 3, use = variant == 1 || variant == 3 || variant == 4, miss = variant == 4;
            Part p;
            Sketch s = sketchOn("sketch1", 0), across = sketchOn("sketch2", 0);
            const int a = line(s, 0, 0, 2, 0), b = miss ? line(across, 5, -1, 5, 1) : line(across, 1, -1, 1, 1);
            p.sketches = {s, across};
            const std::string root = "extrude1/side/e" + std::to_string(a), cutter = "extrude2/side/e" + std::to_string(b);
            Feature knife = feature("extrude2", Kind::Extrude, "sketch2", 8); knife.endType = Feature::EndMidPlane;
            Feature sl; sl.id = "splitline1"; sl.kind = Kind::SplitLine; sl.splitType = Feature::kSplitIntersection; sl.splitTools = {cutter};
            sl.keepSurfaces = keep; sl.splitUseTools = use;
            p.features = {feature("extrude1", Kind::Extrude, "sketch1", 3), knife, sl};
            Out o = make(p);
            const std::string name = "split line, original " + std::string(keep ? "kept" : "used up") + ", cutter " + (use ? "used up" : "kept") + (miss ? ", missing it" : "");
            const int want = miss ? 2 : 2 + (keep ? 1 : 0) + (use ? 0 : 1);
            check(o.b.ok && o.m.ok && sheetCount(o) == want, name + ": " + std::to_string(want) + " faces, got " + std::to_string(sheetCount(o)) + " " + o.b.error);
            check(hasRoot(o, root) == (keep || miss) && hasRoot(o, cutter) == (!use || miss) && hasRoot(o, "splitline1/" + root + "/s1") == !miss && hasRoot(o, "splitline1/" + root + "/s2") == !miss, name + ": each under its name");
            Part back;
            std::string err;
            check(parseProject(serializeProject(p), back, &err) && serializeProject(back) == serializeProject(p) && back.features[2].keepSurfaces == keep && back.features[2].splitUseTools == use, name + ": saves and loads: " + err);
        }
    }
    {
        // A tube's four walls and two caps knit into one closed surface, then into a solid 2 x 2 x 2.
        Part p;
        Sketch tube = sketchOn("sketch1", 0);
        skAddRectangle(tube, -1, -1, 1, 1);
        Sketch caps = sketchOn("sketch2", 1); // XZ: a line at each end of the tube, across it
        line(caps, -1, -1, 1, -1);
        line(caps, -1, 1, 1, 1);
        p.sketches = {tube, caps};
        Feature walls = feature("extrude1", Kind::Extrude, "sketch1", 2); walls.endType = Feature::EndMidPlane;
        Feature ends = feature("extrude2", Kind::Extrude, "sketch2", 2); ends.endType = Feature::EndMidPlane;
        Feature k; k.id = "knit1"; k.kind = Kind::Knit; k.op = Op::NewBody; k.tolerance = 1e-5; k.makeSolid = true;
        k.surfaceFaces = {"extrude1/side/e" + std::to_string(tube.entities[0].id), "extrude2/side/e" + std::to_string(caps.entities[0].id), "extrude2/side/e" + std::to_string(caps.entities[1].id)};
        p.features = {walls, ends, k};
        Out o = make(p);
        healthy(o, "knit into a solid");
        check(std::abs(solidVolume(o) - 8) < 1e-6 && sheetCount(o) == 0, "knit: a closed knit makes a solid of volume 8, got " + std::to_string(solidVolume(o)) + "; " + issuesText(o));
        {
            std::string roots;
            for (const FaceRec& r : o.b.faces) roots += r.root + " ";
            check(hasRoot(o, "extrude2/side/e" + std::to_string(caps.entities[0].id)) && hasRoot(o, walls.id + "/side/e" + std::to_string(tube.entities[0].id)), "knit: faces keep their names: " + roots);
            for (int variant = 0; variant < 2; ++variant) {
                Part q = p;
                if (variant == 0) q.features[2].mergeFaces = false; else q.features[2].makeSolid = false;
                Out v = make(q);
                std::string r2;
                for (const FaceRec& r : v.b.faces) r2 += r.root + " ";
                check(hasRoot(v, "extrude2/side/e" + std::to_string(caps.entities[0].id)), std::string("knit: names kept ") + (variant ? "as a surface: " : "without merging: ") + r2);
            }
        }
        // Without the ends it can't close, so it stays a surface and says why. (The ends are left out of the part: apart,
        // their edges would lie on the tube's, and the mesh check joins edges by where they are.)
        p.features.erase(p.features.begin() + 1);
        p.features[1].surfaceFaces.resize(1);
        Out open = make(p);
        meshed(open, "knit with gaps", true);
        check(anyIssue(open, "can't be made a solid") && solidVolume(open) == 0, "knit: an open result stays a surface, with a warning");
        p.features[1].makeSolid = false;
        Out plain = make(p);
        check(plain.b.ok && sheetCount(plain) == 4 && hasRoot(plain, walls.id + "/side/e" + std::to_string(tube.entities[0].id)), "knit: the knit tube, 4 faces keeping their names, got " + std::to_string(sheetCount(plain)));
        Part back;
        std::string err;
        check(parseProject(serializeProject(p), back, &err) && serializeProject(back) == serializeProject(p) && back.features[1].tolerance == 1e-5, "knit saves and loads: " + err);
    }
    {
        // A solid added after a surface: the boolean leaves the surface alone, and a block merged with it keeps 8.
        Part p;
        Sketch s = sketchOn("sketch1", 0);
        line(s, 5, 0, 7, 0);
        p.sketches = {s};
        p.features = {feature("extrude1", Kind::Extrude, "sketch1", 1)};
        prim(p, "cube1", Shape::Block, Op::Union, 0, 0, 0, 2, 2, 2);
        prim(p, "cube2", Shape::Block, Op::Union, 1, 0, 0, 2, 2, 2);
        Out o = make(p);
        meshed(o, "solids beside a surface", true);
        check(std::abs(solidVolume(o) - 12) < 1e-6 && sheetCount(o) == 1, "solids beside a surface: they merge to 12, the surface stays, got " + std::to_string(solidVolume(o)));
    }
}

// Fill and Blend surfaces, and normals where a surface closes to a point.
static void patchTests() {
    std::puts("[U] Fill and blend surfaces");
    const double pi = 3.14159265358979323846;
    auto num = [](double v) { char t[32]; std::snprintf(t, sizeof t, "%.3g", v); return std::string(t); };
    auto fits = [&](const std::string& name, const PatchFit& fit, int contact) {
        check(fit.gap < 1e-6 && (contact < 1 || fit.angle < 1e-3) && (contact < 2 || fit.curvature < 1e-4) && (contact < 3 || fit.rate < 1e-3),
              name + ": meets its faces, gap " + num(fit.gap) + " angle " + num(fit.angle) + " curvature " + num(fit.curvature) + " rate " + num(fit.rate));
    };
    auto rim = [](const std::string& root, double x, double y, double z) { PlaneRef r; r.type = PlaneRef::Edge; r.key = edgeKey(root, kOpenEdgeSide); r.hint[0] = x; r.hint[1] = y; r.hint[2] = z; return r; };
    auto areaOf = [](const Out& o, const std::string& prefix) { double s = 0; for (const FaceRec& r : o.b.faces) if (r.root.rfind(prefix, 0) == 0) { GProp_GProps g; BRepGProp::SurfaceProperties(r.face, g); s += g.Mass(); } return s / (o.b.resolved.scale * o.b.resolved.scale); };
    // Against the surfaces themselves: the sides a feature continues, by its edges, and its own faces.
    auto measured = [](const Out& o, const std::string& id, const std::vector<std::string>& roots) {
        std::vector<TopoDS_Face> patch;
        std::vector<PatchSide> sides;
        for (const FaceRec& r : o.b.faces) if (r.root.rfind(id + "/", 0) == 0) patch.push_back(r.face);
        Bnd_Box box;
        for (const TopoDS_Face& p : patch) BRepBndLib::Add(p, box);
        for (const FaceRec& r : o.b.faces) {
            if (std::find(roots.begin(), roots.end(), r.root) == roots.end()) continue;
            for (TopExp_Explorer e(r.face, TopAbs_EDGE); e.More(); e.Next()) {
                const TopoDS_Edge edge = TopoDS::Edge(e.Current());
                double nearest = 1e300;
                BRepAdaptor_Curve c(edge);
                BRepBuilderAPI_MakeVertex at(c.Value(c.FirstParameter() + 0.37 * (c.LastParameter() - c.FirstParameter())));
                for (const TopoDS_Face& p : patch) nearest = std::min(nearest, BRepExtrema_DistShapeShape(at.Vertex(), p).Value());
                if (nearest < 1e-5 * std::sqrt(box.SquareExtent())) sides.push_back({edge, r.face, 3});
            }
        }
        PatchFit fit = measurePatch(sides, patch);
        if (sides.empty() || patch.empty()) fit.gap = 1e9;
        const double s = o.b.resolved.scale; // in part units
        fit.gap /= s; fit.curvature *= s; fit.rate *= s * s;
        return fit;
    };
    {
        // Two arcs extruded: curved sheets, each bending along the way the blend leaves it.
        Part p;
        Sketch s; s.id = "sketch1"; s.plane = 0;
        const int a = skAddArcThrough(s, skAddPoint(s, -2, 0), skAddPoint(s, -1, 1), -1.6, 0.8), b = skAddArcThrough(s, skAddPoint(s, 1, 1.5), skAddPoint(s, 2.5, 0), 2, 1.2);
        p.sketches = {s};
        Feature e; e.id = "extrude1"; e.kind = Kind::Extrude; e.op = Op::NewBody; e.sketch = "sketch1"; e.c = 1; e.surface = true;
        Feature f; f.id = "blendsurface1"; f.kind = Kind::BlendSurface; f.op = Op::NewBody;
        const std::string ra = "extrude1/side/e" + std::to_string(a), rb = "extrude1/side/e" + std::to_string(b);
        f.planeRefs = {rim(ra, -1, 1, 0.5)};
        f.planeRefs2 = {rim(rb, 1, 1.5, 0.5)};
        p.features = {e, f};
        for (int n = 0; n <= 3; ++n) {
            p.features[1].contact = p.features[1].contact2 = n;
            const Out o = make(p);
            const std::string name = "blend G" + std::to_string(n);
            check(o.b.ok && o.m.ok && o.c.closed(), name + ": builds and meshes " + o.b.error);
            if (!o.b.ok) continue;
            fits(name, measured(o, "blendsurface1", {ra, rb}), n);
        }
        p.features[1].pull1 = 0.6;
        p.features[1].contact = 1;
        p.features[1].flipNormal = true;
        p.features[1].patchEdges[f.planeRefs[0].key].other = true;
        const std::string text = serializeProject(p);
        Part back;
        std::string err;
        check(parseProject(text, back, &err) && serializeProject(back) == text && back.features[1].kind == Kind::BlendSurface && back.features[1].pull1 == 0.6 && back.features[1].contact == 1 &&
              back.features[1].contact2 == 3 && back.features[1].flipNormal && back.features[1].patchEdges.size() == 1, "blend surface saves and loads: " + err);
        p.features[1].planeRefs2.clear();
        check(!make(p).b.ok, "a blend with one side is refused");
    }
    {
        // A tube whose two ends are filled tangent to its wall, then knit into a closed solid.
        Part p;
        Sketch s; s.id = "sketch1"; s.plane = 0;
        const int c = skAddCircle(s, skAddPoint(s, 0, 0), 1);
        p.sketches = {s};
        Feature e; e.id = "extrude1"; e.kind = Kind::Extrude; e.op = Op::NewBody; e.sketch = "sketch1"; e.c = 2; e.surface = true;
        const std::string wall = "extrude1/side/e" + std::to_string(c);
        p.features = {e};
        for (int k = 0; k < 2; ++k) {
            Feature f; f.id = "fillsurface" + std::to_string(k + 1); f.kind = Kind::FillSurface; f.op = Op::NewBody;
            f.planeRefs = {rim(wall, -1, 0, k ? 2 : 0)};
            p.features.push_back(f);
        }
        for (int n = 0; n <= 2; ++n) {
            p.features[1].contact = p.features[2].contact = n;
            const Out o = make(p);
            const std::string name = "tube ends filled G" + std::to_string(n);
            check(o.b.ok && o.m.ok && o.c.closed(), name + ": builds and meshes " + o.b.error);
            if (!o.b.ok) continue;
            fits(name, measured(o, "fillsurface1", {wall}), n);
            fits(name + ", other end", measured(o, "fillsurface2", {wall}), n);
            if (!n) check(std::abs(areaOf(o, "fillsurface1/") - pi) < 1e-4, "a rim filled G0 is a flat disc, area " + num(areaOf(o, "fillsurface1/")));
            Part q = p;
            Feature k; k.id = "knit1"; k.kind = Kind::Knit; k.op = Op::NewBody; k.makeSolid = true; k.surfaceFaces = {wall, "fillsurface1/face1", "fillsurface2/face1"};
            q.features.push_back(k);
            const Out solid = make(q);
            check(solid.b.ok && solid.m.ok && solid.c.closed() && solid.c.boundaryEdges == 0 && (n ? solid.c.volume > 2 * pi + 0.5 : std::abs(solid.c.volume - 2 * pi) < 0.1),
                  name + ", knit: a closed solid, volume " + num(solid.c.volume) + " open " + std::to_string(solid.c.boundaryEdges) + " " + solid.b.error);
        }
        const std::string text = serializeProject(p);
        Part back;
        std::string err;
        check(parseProject(text, back, &err) && serializeProject(back) == text && back.features[2].contact == 2, "fill surface saves and loads: " + err);
        p.features[2].planeRefs[0].key = "gone | " + std::string(kOpenEdgeSide);
        check(!make(p).b.ok, "a fill whose edge is gone says so");
    }
    {
        // A window in a ball, filled with the ball's curvature: the ball again.
        const TopoDS_Face ball = BRepBuilderAPI_MakeFace(new Geom_SphericalSurface(gp_Ax3(gp_Pnt(0, 0, 0), gp_Dir(1, 0, 0)), 2), 1e-7);
        const TopoDS_Shape cut = BRepAlgoAPI_Cut(ball, BRepPrimAPI_MakeBox(gp_Pnt(-0.7, -0.7, 0), gp_Pnt(0.7, 0.7, 5)).Shape()).Shape();
        std::vector<PatchSide> sides;
        for (TopExp_Explorer f(cut, TopAbs_FACE); f.More(); f.Next())
            for (TopExp_Explorer e(f.Current(), TopAbs_EDGE); e.More(); e.Next()) {
                BRepAdaptor_Curve c(TopoDS::Edge(e.Current()));
                const gp_Pnt m = c.Value(0.5 * (c.FirstParameter() + c.LastParameter()));
                if (!BRep_Tool::Degenerated(TopoDS::Edge(e.Current())) && m.Z() > 1 && std::max(std::abs(m.X()), std::abs(m.Y())) > 0.69 && std::max(std::abs(m.X()), std::abs(m.Y())) < 0.71) sides.push_back({TopoDS::Edge(e.Current()), TopoDS::Face(f.Current()), 2});
            }
        std::vector<TopoDS_Face> made;
        const std::string why = fillLoop(sides, 2, made);
        check(why.empty() && made.size() == 1, "a window in a ball fills, " + std::to_string(sides.size()) + " edges: " + why);
        if (!made.empty()) {
            fits("a window in a ball", measurePatch(sides, made), 2);
            const Handle(Geom_Surface) s = BRep_Tool::Surface(made[0]);
            double off = 0;
            for (double x : {-0.2, 0.0, 0.2}) for (double y : {-0.2, 0.0, 0.2}) off = std::max(off, std::abs(s->Value(0.5 + x, 0.5 + y).Distance(gp_Pnt(0, 0, 0)) - 2));
            check(off < 2e-3, "filled with its curvature it's the ball again, within " + num(off));
        }
    }
    {
        // The ball a view draws: its poles' normals point out, the bottom one down. It came out facing up, a wrong spot in reflections.
        const TopoDS_Face ball = TopoDS::Face(TopExp_Explorer(BRepPrimAPI_MakeSphere(1.0).Shape(), TopAbs_FACE).Current());
        BRepAdaptor_Surface s(ball, true);
        const double flip = ball.Orientation() == TopAbs_REVERSED ? -1 : 1;
        check(normalOn(s, 0.3, -pi / 2).Z() * flip < -0.999999 && normalOn(s, 0.3, pi / 2).Z() * flip > 0.999999, "a ball's poles face out, bottom " + num(normalOn(s, 0.3, -pi / 2).Z() * flip));
        const gp_Vec side = normalOn(s, 0.3, 0.4);
        check(std::abs(side.Dot(gp_Vec(std::cos(0.4) * std::cos(0.3), std::cos(0.4) * std::sin(0.3), std::sin(0.4)))) > 0.9999999, "elsewhere it's the ball's own normal");
    }
}

// How far the blend faces whose names start with `first` ("fillet/wall | ") are from the way of one ball touching both their walls.
static double offBall(const Build& b, const std::string& first, double radius, int& rounds, int& tried) {
    auto surfaceOf = [&](const std::string& root) { for (const FaceRec& r : b.faces) if (r.root == root) return BRep_Tool::Surface(r.face); return Handle(Geom_Surface)(); };
    double worst = 0;
    for (const FaceRec& r : b.faces) {
        if (r.root.rfind(first, 0) != 0) continue;
        ++rounds;
        const Handle(Geom_Surface) S = BRep_Tool::Surface(r.face), walls[2] = {surfaceOf(first.substr(first.find('/') + 1, first.size() - first.find('/') - 4)), surfaceOf(r.root.substr(first.size()))};
        if (walls[0].IsNull() || walls[1].IsNull()) { return 1e300; }
        double u0, u1, v0, v1;
        BRepTools::UVBounds(r.face, u0, u1, v0, v1);
        for (int i = 1; i < 8; ++i) for (int j = 1; j < 8; ++j) {
            const gp_Pnt2d at(u0 + (u1 - u0) * i / 8, v0 + (v1 - v0) * j / 8);
            if (BRepClass_FaceClassifier(r.face, at, 1e-9).State() != TopAbs_IN) continue;
            gp_Pnt q; gp_Vec du, dv;
            S->D1(at.X(), at.Y(), q, du, dv);
            const gp_Vec n = du.Crossed(dv).Normalized() * radius;
            double off = 1e300;
            for (int way : {1, -1}) {
                double here = 0;
                for (const Handle(Geom_Surface)& W : walls) { GeomAPI_ProjectPointOnSurf pr(q.Translated(n * way), W); here = std::max(here, pr.NbPoints() ? std::abs(pr.LowerDistance() - radius) : 1e300); }
                off = std::min(off, here);
            }
            worst = std::max(worst, off);
            ++tried;
        }
    }
    return worst;
}

// Fillets on surface bodies: the kernel's blend on an open shell, the round in the angle between the two faces.
static void surfaceFilletTests() {
    std::puts("[U] Surface fillets");
    const double pi = 3.14159265358979323846;
    auto area = [](const Out& o, const std::string& prefix) {
        double s = 0;
        for (const FaceRec& r : o.b.faces) if (r.root.rfind(prefix, 0) == 0) { GProp_GProps g; BRepGProp::SurfaceProperties(r.face, g); s += g.Mass(); }
        return s;
    };
    auto sheetShape = [](const Out& o, const std::string& name, size_t faces) {
        if (!o.b.ok) { check(false, name + ": rebuild failed: " + o.b.error); return; }
        if (!o.m.ok) { check(false, name + ": mesh failed: " + issuesText(o)); return; }
        check(o.c.closed() && o.c.boundaryEdges > 0, name + ": no holes besides its open border: open=" + std::to_string(o.c.openEdges) + " flipped=" + std::to_string(o.c.flippedEdges) + " border=" + std::to_string(o.c.boundaryEdges));
        check(o.c.uvOverlaps == 0 && o.c.islandOverlaps == 0 && o.c.maxDensityError < 0.08, name + ": UVs without overlap, density error " + std::to_string(o.c.maxDensityError));
        check(o.b.faces.size() == faces, name + ": " + std::to_string(faces) + " faces, got " + std::to_string(o.b.faces.size()));
    };
    // Kept in build/surface_fillets for a look at the FBX in Blender (argon_tests --fbx, tools/check_fbx.py).
    auto keep = [](const Part& p, const char* name) {
        std::error_code ec;
        std::filesystem::create_directories("build/surface_fillets", ec);
        if (FILE* f = std::fopen((std::string("build/surface_fillets/") + name + ".anv").c_str(), "wb")) { const std::string t = serializeProject(p); std::fwrite(t.data(), 1, t.size(), f); std::fclose(f); }
    };
    auto line = [](Sketch& s, double x0, double y0, double x1, double y1) { return skAddLine(s, skAddPoint(s, x0, y0), skAddPoint(s, x1, y1)); };
    auto lShape = [&](int& a, int& b) {
        Part p;
        Sketch s; s.id = "sketch1"; s.plane = 0;
        a = line(s, 0, 0, 2, 0);
        b = skAddLine(s, s.entities.back().p1, skAddPoint(s, 2, 1));
        p.sketches = {s};
        Feature f; f.id = "extrude1"; f.kind = Kind::Extrude; f.op = Op::NewBody; f.sketch = "sketch1"; f.c = 3; f.surface = true;
        p.features = {f};
        return p;
    };
    {
        // Between two planar faces, square to each other: the flats lose 0.5 each along 3, the quarter round is 3 pi / 4.
        int a, b;
        Part p = lShape(a, b);
        const std::string fa = "extrude1/side/e" + std::to_string(a), fb = "extrude1/side/e" + std::to_string(b);
        p.features.push_back(blend("fillet1", Kind::Fillet, 0.5, {{fa, fb}}));
        Out o = make(p);
        keep(p, "planes");
        sheetShape(o, "surface fillet between two planes", 3);
        const std::string round = "fillet1/" + edgeKey(fa, fb);
        check(hasRoot(o, round) && std::abs(area(o, round) - 0.75 * pi) < 1e-6, "surface fillet between two planes: the round is named " + round + ", area 3 pi / 4, got " + std::to_string(area(o, round)));
        check(std::abs(area(o, fa) - 4.5) < 1e-6 && std::abs(area(o, fb) - 1.5) < 1e-6, "surface fillet between two planes: the flats keep their names, trimmed to 4.5 and 1.5");
        check(o.b.issues.empty(), "surface fillet between two planes: no warning: " + issuesText(o));
        // A free edge of the same surface is left out with a warning; the shared edge is still rounded.
        p.features.back().edges.push_back({kOpenEdgeSide, fa});
        Out free = make(p);
        sheetShape(free, "surface fillet with a free edge", 3);
        check(free.b.ok && anyIssue(free, "open border") && hasRoot(free, round), "surface fillet: a free edge is refused with a warning, the rest is built: " + issuesText(free));
        Part back;
        std::string err;
        check(parseProject(serializeProject(p), back, &err) && serializeProject(back) == serializeProject(p), "surface fillet with a free edge saves and loads: " + err);
        // Only the free edge: nothing to do, the surface is left as it was.
        p.features.back().edges = {{kOpenEdgeSide, fb}};
        Out only = make(p);
        sheetShape(only, "surface fillet of only a free edge", 2);
        check(only.b.ok && anyIssue(only, "open border"), "surface fillet of only a free edge: refused with a warning: " + issuesText(only));
        // A chamfer goes the same way: a flat strip 0.5 by 0.5 across, 3 long.
        p.features.back() = blend("chamfer1", Kind::Chamfer, 0.5, {{fa, fb}});
        Out ch = make(p);
        sheetShape(ch, "surface chamfer", 3);
        check(std::abs(area(ch, "chamfer1/") - 3 * std::sqrt(0.5)) < 1e-6, "surface chamfer: a strip of area 3 sqrt(0.5), got " + std::to_string(area(ch, "chamfer1/")));
    }
    {
        // A line into a half circle, square to it: a plane meeting a cylinder.
        Part p;
        Sketch s; s.id = "sketch1"; s.plane = 0;
        const int a = line(s, 0, 0, 2, 0);
        const int c = skAddPoint(s, 3, 0), end = skAddPoint(s, 4, 0);
        const int arc = skAddArc(s, c, s.entities.back().p1, end);
        p.sketches = {s};
        Feature f; f.id = "extrude1"; f.kind = Kind::Extrude; f.op = Op::NewBody; f.sketch = "sketch1"; f.c = 3; f.surface = true;
        p.features = {f};
        const std::string fa = "extrude1/side/e" + std::to_string(a), fc = "extrude1/side/e" + std::to_string(arc);
        p.features.push_back(blend("fillet1", Kind::Fillet, 0.3, {{fa, fc}}));
        Out o = make(p);
        keep(p, "plane_cylinder");
        sheetShape(o, "surface fillet between a plane and a cylinder", 3);
        const std::string round = "fillet1/" + edgeKey(fa, fc);
        check(hasRoot(o, round) && area(o, round) > 0, "surface fillet between a plane and a cylinder: the round " + round + " is there");
        check(area(o, fa) < 6 - 1e-3, "surface fillet between a plane and a cylinder: the flat is trimmed, area " + std::to_string(area(o, fa)));
    }
    {
        // Loose ends of a blend on two flats square to each other, 20 long and 10 wide, their borders leaning out by k and m mm over
        // those 10. Where one leans out and the other in, the longer wall's contact goes on to its own border, and the plane through the
        // edge's end and both contacts' ends cuts the blend: x = 20 + (k y + m z) / 10. y and z: a section's points on average, arc its length.
        const double pi = 3.14159265358979323846, mean = 2 - 4 / pi;
        auto want = [](double k, double m, double a, double b, double arc, double y, double z) { // both ends alike
            return 400 + 10 * (k + m) - 20 * (a + b) - (k * a * a + m * b * b) / 10 + arc * (20 + (k * y + m * z) / 5);
        };
        auto round = [&](double k, double m) { return want(k, m, 2, 2, pi, mean, mean); };
        // A plate round a quarter of a tube, 10 in radius, its borders leaning out 4: the plane stands upright on the border, `past` the angle to it at a radius.
        auto past = [](double at) { const double x = (-20 + std::sqrt(400 - 4 * 1.16 * (100 - at * at))) / 2.32; return std::atan2(0.4 * x, 10 + x); };
        double strip = 0, bend = 0;
        for (int i = 0; i < 4000; ++i) {
            const double at = 10 + 2 * (i + 0.5) / 4000, on = 12 - 2 * std::sin(pi / 2 * (i + 0.5) / 4000);
            strip += at * (pi / 2 + 2 * past(at)) * 2 / 4000;
            bend += on * (pi / 2 + 2 * past(on)) * pi / 4000;
        }
        const double plate = 18 * 18 + 8 * 3.2 - 25 * pi; // the square corner, a sliver along each border, less the quarter of the tube
        for (const auto& [name, area2] : std::vector<std::pair<std::string, double>>{{"mixed", round(4, -4)}, {"mixed_mirror", round(-4, 4)}, {"mixed_faces", round(4, -4)}, {"mixed_big", want(4, -4, 6, 6, 3 * pi, 3 * mean, 3 * mean)},
                 {"chamfer_uneven", want(4, -4, 3, 1.5, std::hypot(3, 1.5), 1.5, 0.75)}, {"long_tongue", round(100, -4)}, {"round_wall", plate - strip + 40 * pi + bend},
                 {"split_border", (round(0, -4) + round(4, -4)) / 2}, // points along the border at one end change nothing
                 {"both_out", round(0, 0) + 80}, {"only_longer", round(0, -4) + 200}, {"turns_off", round(0, -4) + 3.8}}) { // these three stay square: both go on, or the longer one's contact never meets its border from there
            Part p;
            std::string err;
            const bool loaded = loadProject("tests/parts/surface_loose_" + name + ".anv", p, &err);
            check(loaded, "surface_loose_" + name + ": loads: " + err);
            if (!loaded) continue;
            Out o = make(p);
            const double got = area(o, "") * 1e6;
            check(o.b.ok && std::abs(got - area2) < 0.001, "surface_loose_" + name + ": area " + std::to_string(got) + ", expected " + std::to_string(area2) + " " + o.b.error);
            check(o.m.ok && o.c.closed() && o.c.boundaryEdges > 0, "surface_loose_" + name + ": no holes in the mesh besides its open border: " + issuesText(o));
        }
        // The user's guardrail, a 35.9 mm round: it stays square, with 19.95 mm of new border across the shell. The contact there is highest right at
        // the edge's end, z 159.47, and sinks past it (159.41 at x = -160, 158.88 at x = -150) while the shell's border stays at 170: it
        // never comes back to it, and some 20 mm on the plate's surface ends. The area is pinned, our own result, not a calculated one.
        Part rail;
        std::string err;
        const bool loaded = loadProject("tests/parts/surface_loose_guardrail.anv", rail, &err);
        check(loaded, "surface_loose_guardrail: loads: " + err);
        if (loaded) {
            Out o = make(rail);
            check(o.b.ok && o.m.ok && o.c.closed() && o.c.boundaryEdges > 0, "surface_loose_guardrail: builds, no holes besides its open border: " + o.b.error + issuesText(o));
            GProp_GProps g;
            if (o.b.ok) BRepGProp::SurfaceProperties(o.b.shape, g, 1e-10);
            check(std::abs(g.Mass() * 1e6 - 295942.0854) < 1e-2, "surface_loose_guardrail: area " + std::to_string(g.Mass() * 1e6) + ", expected 295942.0854");
            double square = 0;
            for (const FaceRec& r : o.b.faces) if (r.root == "splitline9/sweep2/side/e149/s1") for (TopExp_Explorer x(r.face, TopAbs_VERTEX); x.More(); x.Next()) {
                const gp_Pnt q = BRep_Tool::Pnt(TopoDS::Vertex(x.Current()));
                if (q.Distance(gp_Pnt(-0.165145, -0.0244773, 0.159472)) < 1e-6) square = q.Distance(gp_Pnt(-0.161112, -0.040944, 0.170)) * 1e3;
            }
            check(std::abs(square - 19.95) < 0.01, "surface_loose_guardrail: its round stops square on the shell, " + std::to_string(square) + " mm from the edge's end");
        }
    }
    {
        // Open ends that narrow to their corner: over the last L the size goes from full to nothing as k k (3 - 2 k), k from 0 to 1 there.
        // On two flats square to each other a section is one shape q(t) from the edge, scaled by s, so the blend's area is that of
        // (u, s(u) q(t)), summed here. L is 1.5 times the size, or 1.25 times the least that keeps clear of a border that leans in:
        // for a straight one leaning in by the size, 1.125 times the size.
        using Outline = std::vector<std::pair<double, double>>;
        auto want = [](const Outline& q, double flats, double L, int ends) {
            const double a = q.front().first, b = q.back().second;
            double arc = 0, tips = 0;
            for (size_t j = 1; j < q.size(); ++j) arc += std::hypot(q[j].first - q[j - 1].first, q[j].second - q[j - 1].second);
            for (int i = 0; i < 600; ++i) {
                const double k = (i + 0.5) / 600, s = k * k * (3 - 2 * k), d = 6 * k * (1 - k) / L;
                for (size_t j = 1; j < q.size(); ++j) {
                    const auto& [x, y] = q[j - 1];
                    const double dx = q[j].first - x, dy = q[j].second - y, turn = d * (x * dy - y * dx);
                    tips += s * std::sqrt(dx * dx + dy * dy + turn * turn) * L / 600;
                }
            }
            return flats - 20 * (a + b) + ends * (a + b) * L / 2 + arc * (20 - ends * L) + ends * tips;
        };
        auto conic = [](double r, double w) { Outline q; for (int i = 0; i <= 400; ++i) { const double t = i / 400., x = (1 - t) * (1 - t), y = t * t, sum = x + y + 2 * t * (1 - t) * w; q.push_back({x * r / sum, y * r / sum}); } return q; };
        const double circle = std::sqrt(0.5), tight = std::sqrt(2.); // a conic's radius in the middle is its size over (root 2 times its weight): 1 mm for a 2 mm one
        for (const auto& [name, area2] : std::vector<std::pair<std::string, double>>{{"out", want(conic(2, circle), 480, 3, 2)}, {"big", want(conic(6, circle), 480, 9, 2)}, {"meet", want(conic(7, circle), 480, 10, 2)},
                 {"conic_radius", want(conic(2, tight), 480, 3, 2)}, {"longer_uneven", want({{3, 0}, {0, 1.5}}, 550, 4.5, 1)}, {"longer_faces", want(conic(2, circle), 550, 3, 1)},
                 {"tube", 472.1823}}) { // round a quarter of a tube, 10 in radius: summed the same way, its sections turning about the tube's axis
            Part p;
            std::string err;
            const bool loaded = loadProject("tests/parts/surface_narrow_" + name + ".anv", p, &err);
            check(loaded, "surface_narrow_" + name + ": loads: " + err);
            if (!loaded) continue;
            Out o = make(p);
            const double got = area(o, "") * 1e6;
            check(o.b.ok && std::abs(got - area2) < 0.001, "surface_narrow_" + name + ": area " + std::to_string(got) + ", expected " + std::to_string(area2) + " " + o.b.error);
            check(o.m.ok && o.c.closed() && o.c.boundaryEdges > 0, "surface_narrow_" + name + ": no holes in the mesh besides its open border: " + issuesText(o));
        }
        {
            // A wall over a 20 mm edge, `lean` narrower for each mm up, and a round of r: what's left of the floor and the wall, and the round,
            // as wide at each height as the wall is. The leaning ones leave the wall before the middle of the edge; the last three have none left.
            auto left = [](double floor, double high, double lean, double r) { return floor - 20 * r + 20 * (high - r) - lean * (high * high - r * r) / 2 + r * (20 * std::acos(0.) - lean * r * (std::acos(0.) - 1)); };
            for (const auto& [name, area2] : std::vector<std::pair<std::string, double>>{{"slant_ends_before_middle", left(400, 10, 1.9, 5.7)}, {"slant_wide_ends_before_middle", left(400, 10, 1.3, 8)},
                     {"slant_flare_ends_before_middle", 336.7805}, // pinned: its floor leans out from the edge too
                     {"wall_exactly_as_high", left(600, 9.5, 2.1, 9.5)}, {"both_walls_taken", left(200, 10, 0, 10)}}) {
                Part p;
                std::string err;
                const bool loaded = loadProject("tests/parts/surface_" + name + ".anv", p, &err);
                check(loaded, "surface_" + name + ": loads: " + err);
                if (!loaded) continue;
                Out o = make(p);
                const double got = area(o, "") * 1e6;
                check(o.b.ok && std::abs(got - area2) < 0.001, "surface_" + name + ": area " + std::to_string(got) + ", expected " + std::to_string(area2) + " " + o.b.error);
                check(o.m.ok && o.c.closed() && o.c.boundaryEdges > 0, "surface_" + name + ": no holes in the mesh besides its open border: " + issuesText(o));
            }
            // Really too large: the largest that fits is named, and it builds.
            for (const auto& [name, says, most] : std::vector<std::tuple<std::string, std::string, double>>{{"wall_too_low", "The most that fits is 9.5.", 9.5}, {"narrow_names_most", "the most that fits is 8.4656", 8.4656}}) {
                Part p;
                std::string err;
                check(loadProject("tests/parts/surface_" + name + ".anv", p, &err), "surface_" + name + ": loads: " + err);
                const Build b = rebuild(p);
                check(!b.ok && b.error.find(says) != std::string::npos, "surface_" + name + ": names the largest that fits: " + b.error);
                p.features.back().radius = most;
                check(rebuild(p).ok, "surface_" + name + ": the largest it names builds");
            }
        }
        {
            Part p, back;
            std::string err;
            check(loadProject("tests/parts/surface_narrow_no_room.anv", p, &err), "surface_narrow_no_room: loads: " + err);
            const Build b = rebuild(p);
            check(!b.ok && b.error.find("no room for its open ends to narrow") != std::string::npos, "surface_narrow_no_room: says why it can't: " + b.error);
            const std::string text = serializeProject(p);
            check(parseProject(text, back, &err) && back.features.back().narrowEnds && serializeProject(back) == text, "narrowing open ends survives saving: " + err);
            p.features.back().narrowEnds = false;
            const std::string off = serializeProject(p);
            check(off.find("narrowends") == std::string::npos && parseProject(off, back, &err) && !back.features.back().narrowEnds && rebuild(back).ok, "a part without the line keeps its open ends at full size: " + err);
        }
        {
            // The guardrail without the fillet it leaves to the textures, as its game mesh is built: the round is two chains, each the
            // other's mirror image. The second used to fail: the corner's 0.2 mm were taken for the next wall's, and that undid the rest.
            Part p;
            std::string err;
            check(loadProject("tests/parts/surface_narrow_guardrail_halves.anv", p, &err), "surface_narrow_guardrail_halves: loads: " + err);
            const Out o = make(p);
            check(o.b.ok && o.m.ok && o.c.closed() && o.c.boundaryEdges > 0, "surface_narrow_guardrail_halves: builds, no holes besides its open border: " + o.b.error + issuesText(o));
            double half[2] = {0, 0};
            for (const FaceRec& r : o.b.faces) if (r.feature == "fillet12") { GProp_GProps g; BRepGProp::SurfaceProperties(r.face, g); half[g.CentreOfMass().Z() > 0] += g.Mass() * 1e6; }
            check(half[0] > 15000 && std::abs(half[0] - half[1]) < 0.1, "surface_narrow_guardrail_halves: both alike, " + std::to_string(half[0]) + " and " + std::to_string(half[1]) + " mm2");
        }
        // The user's guardrail. The plate's border leaves the corner along the edge, so there the round has to start narrowing some 150 mm back.
        Part rail;
        std::string err;
        check(loadProject("tests/parts/surface_narrow_guardrail.anv", rail, &err), "surface_narrow_guardrail: loads: " + err);
        Out o = make(rail);
        check(o.b.ok && o.m.ok && o.c.closed() && o.c.boundaryEdges > 0, "surface_narrow_guardrail: builds, no holes besides its open border: " + o.b.error + issuesText(o));
        rail.features.pop_back();
        const Build bare = rebuild(rail);
        check(bare.ok, "surface_narrow_guardrail: builds without the round");
        if (o.b.ok && bare.ok) {
            auto openEdges = [](const TopoDS_Shape& s) {
                TopTools_IndexedDataMapOfShapeListOfShape uses;
                TopExp::MapShapesAndAncestors(s, TopAbs_EDGE, TopAbs_FACE, uses);
                std::vector<TopoDS_Edge> open;
                for (int i = 1; i <= uses.Extent(); ++i) if (uses(i).Extent() == 1 && !BRep_Tool::Degenerated(TopoDS::Edge(uses.FindKey(i)))) open.push_back(TopoDS::Edge(uses.FindKey(i)));
                return open;
            };
            BRep_Builder bb;
            TopoDS_Compound was;
            bb.MakeCompound(was);
            double before = 0, after = 0, off = 0;
            for (const TopoDS_Edge& e : openEdges(bare.shape)) { bb.Add(was, e); GProp_GProps g; BRepGProp::LinearProperties(e, g); before += g.Mass(); }
            for (const TopoDS_Edge& e : openEdges(o.b.shape)) {
                GProp_GProps g;
                BRepGProp::LinearProperties(e, g);
                after += g.Mass();
                const BRepAdaptor_Curve c(e);
                for (int i = 0; i <= 8; ++i) off = std::max(off, BRepExtrema_DistShapeShape(BRepBuilderAPI_MakeVertex(c.Value(c.FirstParameter() + (c.LastParameter() - c.FirstParameter()) * i / 8)).Vertex(), was).Value());
            }
            // For its last 1.8 mm the plate's border runs 7 to 11 um from the edge, nearer than the 9.6 and 5 um the part gives for them:
            // one line, as far as it's known, so there the round ends the surface instead.
            check(std::abs(after - before) < 1e-6 && off < 1.46e-5, "surface_narrow_guardrail: its open border is the one it had, " + std::to_string(before * 1e3) + " mm, now " + std::to_string(after * 1e3) + ", at most " + std::to_string(off * 1e3) + " off it");
            // Its size: a round's smallest radius across. Full between the two joins, and at a join both faces lean alike.
            std::vector<TopoDS_Face> rounds;
            for (const FaceRec& r : o.b.faces) if (r.feature == "fillet12") rounds.push_back(r.face);
            double least = 1e9, most = 0, bend = 0;
            int joins = 0;
            for (const TopoDS_Face& face : rounds) {
                for (TopExp_Explorer x(face, TopAbs_EDGE); x.More(); x.Next()) for (const TopoDS_Face& other : rounds) if (!other.IsSame(face)) {
                    const TopoDS_Edge e = TopoDS::Edge(x.Current());
                    double a, b;
                    TopoDS_Face owner;
                    for (TopExp_Explorer y(other, TopAbs_EDGE); y.More(); y.Next()) if (y.Current().IsSame(e)) owner = other;
                    if (owner.IsNull() || BRep_Tool::Degenerated(e)) continue;
                    const Handle(Geom2d_Curve) c1 = BRep_Tool::CurveOnSurface(e, face, a, b), c2 = BRep_Tool::CurveOnSurface(e, owner, a, b);
                    if (std::abs(BRepAdaptor_Curve(e).Value(a).X() + 0.3058) > 0.0005) continue; // the joins are at x = -305.6 to -306.1
                    ++joins;
                    for (int i = 0; i <= 8; ++i) {
                        gp_Pnt p; gp_Vec u1, v1, u2, v2;
                        const gp_Pnt2d at1 = c1->Value(a + (b - a) * i / 8), at2 = c2->Value(a + (b - a) * i / 8);
                        BRepAdaptor_Surface(face).D1(at1.X(), at1.Y(), p, u1, v1);
                        BRepAdaptor_Surface(owner).D1(at2.X(), at2.Y(), p, u2, v2);
                        bend = std::max(bend, std::asin(std::min(1., u1.Crossed(v1).Normalized().Crossed(u2.Crossed(v2).Normalized()).Magnitude())) * 180 / 3.14159265358979323846);
                    }
                }
            }
            for (const FaceRec& r : o.b.faces) if (r.feature == "fillet12" && r.root.find("e149") != std::string::npos) {
                GProp_GProps g;
                BRepGProp::SurfaceProperties(r.face, g);
                if (g.Mass() < 4e-3 || g.Mass() > 5e-3) continue; // the full-size one beside a join, 4700 mm2
                const BRepAdaptor_Surface s(r.face);
                for (int i = 1; i < 12; ++i) for (int j = 1; j < 6; ++j) {
                    gp_Pnt p; gp_Vec u, v, uu, vv, uv;
                    s.D2(s.FirstUParameter() + (s.LastUParameter() - s.FirstUParameter()) * i / 12, s.FirstVParameter() + (s.LastVParameter() - s.FirstVParameter()) * j / 6, p, u, v, uu, vv, uv);
                    const gp_Vec n = u.Crossed(v).Normalized();
                    const double E = u.Dot(u), F = u.Dot(v), G = v.Dot(v), e = uu.Dot(n), f = uv.Dot(n), h = vv.Dot(n);
                    const double mean = (e * G - 2 * f * F + h * E) / (2 * (E * G - F * F)), gauss = (e * h - f * f) / (E * G - F * F), radius = 1e3 / (std::abs(mean) + std::sqrt(std::max(0., mean * mean - gauss)));
                    least = std::min(least, radius);
                    most = std::max(most, radius);
                }
            }
            check(joins == 4 && bend < 0.05, "surface_narrow_guardrail: smooth where it starts to narrow, " + std::to_string(joins) + " sides of joins, at most " + std::to_string(bend) + " degrees");
            check(std::abs(least - 35.9) < 0.01 && std::abs(most - 35.9) < 0.01, "surface_narrow_guardrail: 35.9 mm up to there, " + std::to_string(least) + " to " + std::to_string(most));
        }
    }
    {
        // The user's guardrail end: a round larger than two of the corners it turns, whose contacts leave the sheet on slanting
        // borders. Each face of it is the way of one 36.5 mm ball touching both its walls; the far wall used to be cut square
        // where the first contact ran off, 75 mm early.
        Part p;
        std::string err;
        const bool loaded = loadProject("tests/parts/fillet_guardrail_open_ends.anv", p, &err);
        check(loaded, "guardrail: loads: " + err);
        if (loaded) {
            Out o = make(p);
            const std::string name = "fillet past two tight corners of an open sheet", first = "fillet12/splitline7/splitline6/extrude2/side/e7/s2/s1 | ";
            check(o.b.ok && o.m.ok && o.c.closed() && o.c.boundaryEdges > 0, name + ": no holes besides its open border: " + o.b.error + issuesText(o));
            check(!anyIssue(o, "fillet12: "), name + ": the fillet gives no warning: " + issuesText(o));
            int rounds = 0, tried = 0;
            const double worst = offBall(o.b, first, 0.0365, rounds, tried);
            check(rounds == 9 && tried > 150 && worst < 1e-7, name + ": 9 faces, a ball touching both walls at every point, got " + std::to_string(rounds) + " faces, " + std::to_string(tried) + " points, worst " + std::to_string(worst * 1e6) + " um off");
        }
    }
    {
        // One fillet on a block's edge and on a surface's edge: both rounded, each on its own body.
        int a, b;
        Part p = lShape(a, b);
        prim(p, "cube1", Shape::Block, Op::NewBody, 5, 0, 0, 2, 2, 2);
        Out plain = make(p);
        std::string cubeA, cubeB;
        for (const EdgeInfo& e : plain.m.edges) {
            const size_t sep = e.key.find(" | ");
            if (e.open || e.wallSeam || sep == std::string::npos || e.key.rfind("cube1", 0) != 0 || e.key.find("cube1", sep) == std::string::npos) continue;
            cubeA = e.key.substr(0, sep); cubeB = e.key.substr(sep + 3);
            break;
        }
        const std::string fa = "extrude1/side/e" + std::to_string(a), fb = "extrude1/side/e" + std::to_string(b);
        p.features.push_back(blend("fillet1", Kind::Fillet, 0.25, {{cubeA, cubeB}, {fa, fb}}));
        Out o = make(p);
        keep(p, "solid_and_surface");
        check(o.b.ok && o.m.ok && hasRoot(o, "fillet1/" + edgeKey(cubeA, cubeB)) && hasRoot(o, "fillet1/" + edgeKey(fa, fb)),
              "fillet across a solid and a surface: both edges rounded: " + o.b.error + issuesText(o));
        check(o.b.ok && o.c.uvOverlaps == 0 && o.c.islandOverlaps == 0 && o.b.issues.empty(), "fillet across a solid and a surface: clean: " + issuesText(o));
    }
}

// An extrude's own draft, which is the Draft feature's (tiltFaces) on its walls.
static void extrudeDraftTests() {
    std::puts("[D] Extrude with draft");
    const double pi = 3.14159265358979323846, t10 = std::tan(10 * pi / 180);
    auto volume = [](const Build& b) { GProp_GProps g; if (!b.shape.IsNull()) BRepGProp::VolumeProperties(b.shape, g); return g.Mass(); };
    auto frustum = [](double bottom, double top, double h) { return h / 3 * (bottom * bottom + top * top + bottom * top); };
    auto cone = [pi](double r0, double r1, double h) { return pi * h / 3 * (r0 * r0 + r1 * r1 + r0 * r1); };
    auto drafted = [](double depth, double angle) { Feature f; f.id = "extrude1"; f.kind = Kind::Extrude; f.op = Op::Base; f.sketch = "sketch1"; f.c = depth; f.draftOn = true; f.draftAngle = angle; return f; };
    auto circle = [](Sketch& s, double x, double y, double r) { s.points.push_back({50, x, y}); SkEntity e; e.id = 60; e.type = SkType::Circle; e.p0 = 50; e.r = r; s.entities.push_back(e); s.nextId = 100; };
    auto expect = [&](const Part& p, double want, const std::string& name) {
        Out o = make(p);
        healthy(o, name);
        check(std::abs(volume(o.b) - want) < 1e-6, name + ": volume " + std::to_string(volume(o.b)) + ", expected " + std::to_string(want) + " " + o.b.error);
        return o;
    };
    Part block; block.sketches = {rectSketch(2, 2)}; block.features = {drafted(1, 10)};
    const Out in = expect(block, frustum(2, 2 - 2 * t10, 1), "drafted block");
    {
        Part p = block; p.features[0].draftOn = false;
        const Out plain = expect(p, 4, "draft switched off");
        std::set<std::string> a, b;
        for (const FaceRec& r : in.b.faces) a.insert(r.root);
        for (const FaceRec& r : plain.b.faces) b.insert(r.root);
        check(a == b && a.size() == 6, "a draft keeps every face's name");
        Part back;
        std::string err;
        check(parseProject(serializeProject(block), back, &err) && serializeProject(back) == serializeProject(block) && back.features[0].draftOn && back.features[0].draftAngle == 10, "an extrude's draft saves and loads: " + err);
        check(serializeProject(Part(p)).find("extrudedraft\t0\t10") != std::string::npos, "a switched off draft keeps its angle");
        p.features[0].draftAngle = Feature().draftAngle;
        check(serializeProject(p).find("extrudedraft") == std::string::npos, "an extrude without a draft saves as before");
    }
    { Part p = block; p.features[0].draftAngle = -10; expect(p, frustum(2, 2 + 2 * t10, 1), "block drafted outward"); }
    { Part p = block; p.features[0].c = -1; expect(p, frustum(2, 2 - 2 * t10, 1), "drafted block going the other way"); }
    { Part p = block; p.features[0].startType = Feature::StartOffset; p.features[0].fromDistance = 3; expect(p, frustum(2, 2 - 2 * t10, 1), "drafted block with an offset start"); }
    {
        Part p = block;
        p.variables.push_back({"lean", "8+2"});
        p.features[0].draftAngle = 1;
        p.features[0].exprs["draftangle"] = "lean";
        expect(p, frustum(2, 2 - 2 * t10, 1), "draft angle from a variable");
    }
    { Part p = block; p.sketches[0].points.clear(); p.sketches[0].entities.clear(); circle(p.sketches[0], 0, 0, 1); expect(p, cone(1, 1 - t10, 1), "drafted round profile"); }
    { Part p = block; circle(p.sketches[0], 1, 1, 0.3); expect(p, frustum(2, 2 - 2 * t10, 1) - cone(0.3, 0.3 + t10, 1), "drafted block with a hole"); }
    { // a fillet on a drafted block's edge finds it by name
        Part p = block;
        Feature r; r.id = "fillet1"; r.kind = Kind::Fillet; r.radius = 0.1; r.edges = {{"extrude1/end", "extrude1/side/e11"}};
        p.features.push_back(r);
        Out o = make(p);
        healthy(o, "fillet on a drafted extrude");
        check(!anyIssue(o, "no longer exists"), "fillet on a drafted extrude finds its edge: " + issuesText(o));
    }
    { // a drafted pocket 0.5 deep, narrowing as it goes in
        Part p = block;
        p.features[0] = drafted(1, 10); p.features[0].draftOn = false;
        Sketch s = rectSketch(1, 1, "sketch2");
        for (SkPoint& q : s.points) { q.x += 0.5; q.y += 0.5; }
        p.sketches.push_back(s);
        Feature cut = drafted(0.5, 10); cut.id = "extrude2"; cut.sketch = "sketch2"; cut.op = Op::Cut;
        p.features.push_back(cut);
        expect(p, 4 - frustum(1, 1 - t10, 0.5), "drafted cut");
        p.features[1].endType = Feature::EndThrough;
        Out o = make(p);
        healthy(o, "drafted cut through all");
        check(std::abs(volume(o.b) - (4 - frustum(1, 1 - 2 * t10, 1))) < 1e-6, "drafted cut through all: volume " + std::to_string(volume(o.b)));
    }
    { // a thin wall: both its sides lean in
        Part p = block; p.features[0].thin = true; p.features[0].thickness = 0.5; p.features[0].draftAngle = 5;
        Out o = make(p);
        healthy(o, "drafted thin extrude");
        Part q = p; q.features[0].draftOn = false;
        check(volume(o.b) < volume(make(q).b) - 1e-3, "a drafted thin extrude narrows");
    }
    for (double angle : {46.0, 60.0, 80.0}) { // its walls meet before the end: refused with a reason, never a wrong shape
        Part p = block; p.features[0].draftAngle = angle;
        const Build b = rebuild(p);
        check(!b.ok && b.error.find("draft") != std::string::npos, "a draft of " + std::to_string(angle) + " that closes the outline says so: " + b.error);
    }
    std::string err;
    check(writeFbx(in.m, g_outDir + "/extrude_draft.fbx", &err), "drafted extrude exports: " + err);
}

static void draftTests() {
    std::puts("[D] Draft");
    auto volume = [](const Build& b) { GProp_GProps g; if (!b.shape.IsNull()) BRepGProp::VolumeProperties(b.shape, g); return g.Mass(); };
    auto frustum = [](double bottom, double top, double h) { return h / 3 * (bottom * bottom + top * top + bottom * top); };
    const double t5 = std::tan(5 * 3.14159265358979323846 / 180);
    for (int flip = 0; flip < 2; ++flip) {
        // A 2 x 2 x 1 block standing on XY, its four sides drafted 5 degrees about XY, pulled up: it narrows upward, or
        // widens with the pull reversed.
        Part p;
        prim(p, "cube1", Shape::Block, Op::Base, 0, 0, 0, 2, 2, 1);
        Feature d; d.id = "draft1"; d.kind = Kind::Draft; d.a = 5; d.flipNormal = flip != 0;
        PlaneRef xy; xy.type = PlaneRef::Plane; xy.key = "0";
        d.planeRefs = {xy};
        for (const char* side : {"front", "back", "left", "right"}) d.draftFaces.push_back(face(p, "cube1", side));
        p.features.push_back(d);
        Out o = make(p);
        const std::string name = flip ? "draft pulled down" : "draft pulled up";
        healthy(o, name);
        const double want = frustum(2, flip ? 2 + 2 * t5 : 2 - 2 * t5, 1);
        check(std::abs(volume(o.b) - want) < 1e-6, name + ": volume " + std::to_string(volume(o.b)) + ", expected " + std::to_string(want));
        check(hasRoot(o, face(p, "cube1", "front")) && hasRoot(o, face(p, "cube1", "top")), name + ": faces keep their names");
        Part back;
        std::string err;
        check(parseProject(serializeProject(p), back, &err) && serializeProject(back) == serializeProject(p) && back.features.back().draftFaces.size() == 4, "draft saves and loads: " + err);
    }
    {
        // A cylinder's wall, drafted about its base, becomes a cone.
        Part p;
        prim(p, "cylinder1", Shape::Cylinder, Op::Base, 0, 0, 0, 1, 2);
        Feature d; d.id = "draft1"; d.kind = Kind::Draft; d.a = 5;
        PlaneRef xy; xy.type = PlaneRef::Plane; xy.key = "0";
        d.planeRefs = {xy};
        d.draftFaces = {face(p, "cylinder1", "wall")};
        p.features.push_back(d);
        Out o = make(p);
        healthy(o, "drafted cylinder");
        const double r2 = 1 - 2 * t5, want = 3.14159265358979323846 * 2 / 3 * (1 + r2 * r2 + r2);
        check(std::abs(volume(o.b) - want) < 1e-5, "drafted cylinder: volume " + std::to_string(volume(o.b)) + ", expected " + std::to_string(want));
    }
    {
        // A face that's gone only warns, and the draft keeps it.
        Part p;
        prim(p, "cube1", Shape::Block, Op::Base, 0, 0, 0, 2, 2, 1);
        Feature d; d.id = "draft1"; d.kind = Kind::Draft; d.a = 5;
        PlaneRef xy; xy.type = PlaneRef::Plane; xy.key = "0";
        d.planeRefs = {xy};
        d.draftFaces = {"nothing/here"};
        p.features.push_back(d);
        Out o = make(p);
        healthy(o, "draft of a missing face");
        check(anyIssue(o, "no longer exists"), "draft of a missing face warns");
    }
    {
        // Found with the draft: the plane worked out for a mirror (and a draft) took a plane feature's offset, which a new
        // Feature starts at 1, so every mirror plane sat one unit off what was picked. A block on XY mirrored across XY
        // must reach from -1 to 1.
        Part p;
        prim(p, "cube1", Shape::Block, Op::Base, 0, 0, 0, 2, 2, 1);
        Feature m; m.id = "mirror1"; m.kind = Kind::Mirror;
        PlaneRef xy; xy.type = PlaneRef::Plane; xy.key = "0";
        m.planeRefs = {xy};
        p.features.push_back(m);
        Out o = make(p);
        healthy(o, "mirror across XY");
        Bnd_Box box;
        if (!o.b.shape.IsNull()) BRepBndLib::Add(o.b.shape, box);
        double x0 = 0, y0 = 0, z0 = 0, x1 = 0, y1 = 0, z1 = 0;
        if (!box.IsVoid()) box.Get(x0, y0, z0, x1, y1, z1);
        check(std::abs(z0 + 1) < 1e-5 && std::abs(z1 - 1) < 1e-5, "mirror across XY reaches z -1 to 1, got " + std::to_string(z0) + " to " + std::to_string(z1));
    }
}

// Sketch fillets and chamfers go back to their corner and turn into each other; a Fillet feature into a Chamfer and back.
static void cornerTests() {
    std::puts("[C] Corners restored and switched");
    static constexpr double kPi = 3.14159265358979323846;
    std::string why;
    auto pointAt = [](const Sketch& k, double x, double y) { for (const SkPoint& p : k.points) if (std::hypot(p.x - x, p.y - y) < 1e-6) return p.id; return 0; };
    auto part = [](const Sketch& s) { Part p; p.sketches.push_back(s); return p; };
    auto solved = [&](Sketch& s, const char* name) { // expressions evaluated, then solved
        Part p = part(s);
        std::string err;
        check(resolveParameters(p, &err), std::string(name) + ": resolves: " + err);
        s = p.sketches[0];
        const SolveResult r = solveSketch(s);
        check(r.ok, std::string(name) + ": solves");
        return r.dof;
    };
    auto area = [](const Sketch& s) { // lines and arcs, each once round: the shoelace, plus each arc's own slice
        double a = 0;
        std::vector<const SkEntity*> left;
        for (const SkEntity& e : s.entities) left.push_back(&e);
        int at = 0, first = 0;
        while (!left.empty()) {
            bool found = false;
            for (size_t i = 0; i < left.size(); ++i) {
                const SkEntity* e = left[i];
                const int p = e->type == SkType::Arc ? e->p1 : e->p0, q = e->type == SkType::Arc ? e->p2 : e->p1;
                if (at && p != at && q != at) continue;
                if (!at) first = at = p;
                const bool forward = p == at;
                const SkPoint* A = findPoint(s, forward ? p : q); const SkPoint* B = findPoint(s, forward ? q : p);
                a += (A->x * B->y - B->x * A->y) / 2;
                if (e->type == SkType::Arc) {
                    const SkPoint* c = findPoint(s, e->p0); const SkPoint* P = findPoint(s, p); const SkPoint* Q = findPoint(s, q);
                    double span = std::atan2(Q->y - c->y, Q->x - c->x) - std::atan2(P->y - c->y, P->x - c->x);
                    if (span <= 0) span += 2 * kPi;
                    a += (forward ? 1 : -1) * e->r * e->r * (span - std::sin(span)) / 2;
                }
                at = forward ? q : p;
                left.erase(left.begin() + i);
                found = true;
                break;
            }
            if (!found) return -1.0;
        }
        return at == first ? std::abs(a) : -1.0;
    };
    auto areaIs = [&](const Sketch& s, double want, const std::string& name) { const double got = area(s); check(std::abs(got - want) < 1e-7, name + ": area " + std::to_string(got) + ", expected " + std::to_string(want)); };
    const double pie = 1 - kPi / 4;
    Sketch plain; plain.id = "sketch1";
    skAddRectangle(plain, 0, 0, 4, 2);
    const int corner[4] = {pointAt(plain, 0, 0), pointAt(plain, 4, 0), pointAt(plain, 4, 2), pointAt(plain, 0, 2)};
    skAddConstraint(plain, ConType::Fix, corner[0], 0, 0, 0);
    skAddConstraint(plain, ConType::Distance, corner[0], corner[1], 4);
    skAddConstraint(plain, ConType::Distance, corner[0], corner[3], 2);
    for (bool chamfer : {false, true}) {
        const std::string name = chamfer ? "chamfer" : "fillet";
        Sketch q = plain;
        SkCornerBlend b; double r = 0.5;
        const int made = skCornerBlend(q, corner[0], chamfer, r, 0, b, &why);
        SkCorner found;
        check(skCornerOf(q, made, found) && found.chamfer == chamfer && found.point == corner[0], "a sketch " + name + " is recognised with its corner");
        for (const SkEntity& e : q.entities) if (e.id != made) check(!skCornerOf(q, e.id, found), "a plain side isn't taken for a corner");
        Sketch back = q;
        check(skRestoreCorner(back, made, &why) == corner[0], "a " + name + " goes back to its own corner point: " + why);
        check(back.entities.size() == 4 && back.points.size() == plain.points.size() && back.constraints.size() == plain.constraints.size(), "a restored " + name + " leaves nothing behind");
        check(solved(back, "restored") == 0, "a restored rectangle is fully defined again");
        areaIs(back, 8, "restored " + name);
        // Switched: the curve and its dimension keep their ids; then changed, and back again.
        Sketch w = q;
        check(skSwitchCorners(w, {made}, &why), "a " + name + " switches: " + why);
        const SkEntity* e = findEntity(w, made);
        check(e && e->type == (chamfer ? SkType::Arc : SkType::Line), "a switched " + name + " is the same curve, of the other kind");
        int size = 0;
        for (SkConstraint& c : w.constraints) if (c.id == b.size) { ++size; check(std::abs(c.value - 0.5) < 1e-9 && c.expr.empty(), "the switched size keeps its value"); c.value = 1; }
        check(size == 1, "a switched " + name + " keeps its dimension");
        check(solved(w, "switched") == 0, "a switched " + name + " is fully defined");
        areaIs(w, 8 - (chamfer ? pie : 0.5), "switched " + name + ", resized through its dimension");
        check(skSwitchCorners(w, {made}, &why), "a " + name + " switches back: " + why);
        check(solved(w, "switched back") == 0, "a " + name + " switched back is fully defined");
        areaIs(w, 8 - (chamfer ? 0.5 : pie), name + " switched there and back");
        // Four corners on one size.
        Sketch all = plain;
        int first = 0;
        std::vector<int> curves;
        for (int p : corner) { SkCornerBlend k; double d = 0.5; skCornerBlend(all, p, chamfer, d, first, k, &why); if (!first) first = k.size; curves.push_back(k.curve); }
        auto resize = [&](Sketch& s, double to) { int n = 0; for (SkConstraint& c : s.constraints) if (c.id == first) { c.value = to; ++n; } check(n == 1, "the " + name + "s' shared dimension is still there"); };
        const double cut = chamfer ? 0.5 : pie, other = chamfer ? pie : 0.5; // what a corner of size 1 takes off
        Sketch three = all;
        check(skRestoreCorner(three, curves[0], &why) != 0, "the corner holding the size is restored: " + why);
        resize(three, 0.8);
        check(solved(three, "three left") == 0, "the three others stay defined");
        areaIs(three, 8 - 3 * 0.64 * cut, "the three other " + name + "s follow the size it handed on");
        Sketch two = all;
        check(skSwitchCorners(two, {curves[0], curves[2]}, &why), "two of four switch: " + why);
        resize(two, 0.8);
        check(solved(two, "two of four") == 0, "two of four switched stay defined");
        areaIs(two, 8 - 2 * 0.64 * cut - 2 * 0.25 * other, "the two others keep the shared size, the switched ones their own");
        Sketch four = all;
        check(skSwitchCorners(four, curves, &why), "all four switch: " + why);
        resize(four, 0.8);
        check(solved(four, "all four") == 0, "all four switched stay defined");
        areaIs(four, 8 - 4 * 0.64 * other, "all four switched follow their one size");
        for (int id : curves) check(skRestoreCorner(four, id, &why) != 0, "each is restored: " + why);
        check(four.constraints.size() == plain.constraints.size(), "four restored corners leave no relation behind");
        solved(four, "four restored");
        areaIs(four, 8, "four restored corners");
        // The size driven by an expression keeps it.
        Sketch driven = q;
        for (SkConstraint& c : driven.constraints) if (c.id == b.size) c.expr = "0.3 * 2";
        solved(driven, "driven");
        check(skSwitchCorners(driven, {made}, &why), "a driven " + name + " switches: " + why);
        solved(driven, "driven, switched");
        areaIs(driven, 8 - 0.36 * other, "a driven size still drives it once switched");
        // The corner point deleted by hand: the lines still say where it was.
        if (!chamfer) {
            Sketch lost = q;
            for (SkConstraint& c : lost.constraints) if (c.type == ConType::Fix) c.a = corner[2];
            lost.constraints.erase(std::remove_if(lost.constraints.begin(), lost.constraints.end(), [&](const SkConstraint& c) { return c.a == corner[0] || c.b == corner[0]; }), lost.constraints.end());
            lost.points.erase(std::remove_if(lost.points.begin(), lost.points.end(), [&](const SkPoint& p) { return p.id == corner[0]; }), lost.points.end());
            const int again = skRestoreCorner(lost, made, &why);
            const SkPoint* p = findPoint(lost, again);
            check(p && std::hypot(p->x, p->y) < 1e-9, "a corner whose point was deleted comes back where the lines cross: " + why);
        }
        // A copy in a pattern refuses; its source switches and stays the pattern's.
        Sketch many = q;
        std::vector<int> ids;
        for (const SkEntity& e : many.entities) ids.push_back(e.id);
        const int pattern = skAddPattern(many, ids, false, 0, 2, 10, &why);
        check(pattern != 0, "a rectangle with a " + name + " is patterned: " + why);
        solved(many, "patterned");
        const std::vector<int> copies = many.patterns.empty() ? std::vector<int>{} : many.patterns[0].curves;
        for (int id : copies) if (skCornerOf(many, id, found)) check(skRestoreCorner(many, id, &why) == 0 && why.find("copy") != std::string::npos, "a pattern's copy isn't changed alone");
        check(skSwitchCorners(many, {made}, &why) && many.patterns.size() == 1 && many.patterns[0].sources.size() == ids.size(), "a patterned " + name + " switches and stays patterned: " + why);
        Part mp = part(many);
        check(resolveParameters(mp, &why), "the pattern follows: " + why);
        int arcs = 0;
        for (const SkEntity& e : mp.sketches[0].entities) arcs += e.type == SkType::Arc;
        check(arcs == (chamfer ? 2 : 0), "the copy changes with its source, " + std::to_string(arcs) + " arcs");
        auto copyIsMoved = [&](Sketch& s, const std::string& what) {
            check(solveSketch(s).ok, what + ": solves");
            std::vector<int> points, curves;
            skPatternSources(s, s.patterns[0], points, curves);
            bool moved = points.size() == s.patterns[0].points.size() && curves.size() == s.patterns[0].curves.size();
            for (size_t i = 0; moved && i < points.size(); ++i) { const SkPoint* a = findPoint(s, points[i]); const SkPoint* b = findPoint(s, s.patterns[0].points[i]); moved = a && b && std::hypot(b->x - a->x - 10, b->y - a->y) < 1e-9; }
            check(moved, what + ": the copy is the source, moved");
        };
        copyIsMoved(many, "switched pattern");
        check(many.patterns[0].curves == copies, "a switched pattern's copies keep their curves' ids");
        check(skRestoreCorner(many, made, &why) != 0 && many.patterns.size() == 1, "a patterned " + name + " is restored: " + why);
        copyIsMoved(many, "restored pattern");
        check(many.patterns[0].curves.size() == 4 && std::all_of(many.patterns[0].curves.begin(), many.patterns[0].curves.end(), [&](int id) { return std::find(copies.begin(), copies.end(), id) != copies.end(); }), "its copy goes back to four sides with their ids");
    }
    // Arcs and Beziers get back the exact shape they had.
    for (int kind = 0; kind < 3; ++kind) for (bool chamfer : {false, true}) for (bool flip : {false, true}) {
        Sketch k; k.id = "sketch6";
        const int c = skAddPoint(k, 0, 0), l = skAddPoint(k, -5, 0);
        if (kind == 2) skAddBezierSegment(k, l, skAddPoint(k, -4, 1), skAddPoint(k, -2, 0.5), c);
        else skAddLine(k, l, c);
        if (kind == 0) skAddArc(k, skAddPoint(k, 3, 0), c, skAddPoint(k, 3, -3));
        else {
            const int ha = skAddPoint(k, 0, -2), hb = skAddPoint(k, 2, -4), e = skAddPoint(k, 4, -4);
            if (flip) skAddBezierSegment(k, e, hb, ha, c); else skAddBezierSegment(k, c, ha, hb, e);
        }
        const Sketch was = k;
        const std::string name = std::string(kind == 0 ? "line and arc" : kind == 1 ? "line and Bezier" : "two Beziers") + (chamfer ? ", chamfer" : ", fillet") + (flip ? ", reversed" : "");
        SkCornerBlend b; double r = 0.5;
        check(skCornerBlend(k, c, chamfer, r, 0, b, &why) != 0, name + ": made: " + why);
        solveSketch(k);
        const Sketch cut = k;
        check(skRestoreCorner(k, b.curve, &why) == c, name + ": restored to its own point: " + why);
        double off = 0;
        for (const SkPoint& p : was.points) { const SkPoint* now = findPoint(k, p.id); off = std::max(off, now ? std::hypot(now->x - p.x, now->y - p.y) : 1e9); }
        check(off < 1e-6 && k.points.size() == was.points.size(), name + ": every point is back, off by " + std::to_string(off));
        k = cut;
        check(skSwitchCorners(k, {b.curve}, &why) && solveSketch(k).ok, name + ": switched: " + why);
        check(findEntity(k, b.curve) && findEntity(k, b.curve)->type == (chamfer ? SkType::Arc : SkType::Line), name + ": of the other kind");
    }
    {   // Nothing to go back to, and what only looks like a cut corner.
        Sketch slot; slot.id = "sketch2";
        const int a = skAddPoint(slot, 0, 0), b = skAddPoint(slot, 4, 0), c = skAddPoint(slot, 4, 2), d = skAddPoint(slot, 0, 2), o = skAddPoint(slot, 4, 1);
        const int low = skAddLine(slot, a, b), top = skAddLine(slot, d, c), arc = skAddArc(slot, o, b, c);
        skAddConstraint(slot, ConType::Tangent, low, arc); skAddConstraint(slot, ConType::Tangent, top, arc);
        const size_t points = slot.points.size();
        check(!skRestoreCorner(slot, arc, &why) && !why.empty() && slot.points.size() == points && slot.entities.size() == 3, "a slot's round end has no corner, and nothing changes");
        Sketch tri; tri.id = "sketch3";
        const int p = skAddPoint(tri, 0, 0), q = skAddPoint(tri, 1, 0), r = skAddPoint(tri, 0, 1);
        skAddLine(tri, p, q); skAddLine(tri, p, r);
        const int base = skAddLine(tri, q, r);
        skAddConstraint(tri, ConType::Distance, p, q, 1); skAddConstraint(tri, ConType::Distance, p, r, 1);
        SkCorner found;
        check(!skCornerOf(tri, base, found), "a triangle with two sides dimensioned isn't a chamfer");
        Sketch way; way.id = "sketch4"; way.space = true;
        const int w0 = skAddPoint(way, 0, 0, 0), w1 = skAddPoint(way, 4, 0, 0), w2 = skAddPoint(way, 4, 3, 3);
        skAddLine(way, w0, w1); skAddLine(way, w1, w2);
        const int bend = skSpaceFillet(way, w1, 1, &why);
        check(!skSwitchCorners(way, {bend}, &why) && way.entities.size() == 3, "a 3D sketch's fillet can't be a chamfer, and stays");
        const SkPoint* back = findPoint(way, skRestoreCorner(way, bend, &why));
        check(back && std::hypot(back->x - 4, back->y, back->z) < 1e-9 && way.entities.size() == 2, "a 3D sketch's fillet goes back to its corner: " + why);
    }
    // The features: same id, edges, size and names; what has no match says why and changes nothing.
    auto volume = [](const Build& b) { GProp_GProps g; BRepGProp::VolumeProperties(b.shape, g); return g.Mass(); };
    for (bool uneven : {false, true}) {
        Part p;
        prim(p, "cube1", Shape::Block, Op::Base, 0, 0, 0, 2, 2, 2);
        Feature f = blend("fillet1", Kind::Fillet, 0.2, {{face(p, "cube1", "top"), face(p, "cube1", "front")}});
        f.asymmetric = uneven; f.radius2 = 0.3; f.exprs["radius"] = "0.1 * 2";
        p.features.push_back(f);
        Variable v; v.name = "twice"; v.expr = "fillet1.radius * 2 + fillet1.radius2"; p.variables.push_back(v);
        const std::string saved = serializeProject(p);
        const Build round = rebuild(p);
        check(switchBlend(p, "fillet1", &why) && p.features.back().kind == Kind::Chamfer && p.features.back().id == "fillet1", "a fillet becomes a chamfer: " + why);
        check(p.variables[0].expr == "fillet1.distance * 2 + fillet1.distance2" && p.features.back().exprs.count("distance"), "its values keep driving, and being driven: " + p.variables[0].expr);
        const Build flat = rebuild(p);
        check(round.ok && flat.ok, "both build: " + flat.error);
        check(std::abs(8 - volume(flat) - 0.2 * (uneven ? 0.3 : 0.2)) < 1e-6, "the chamfer cuts the fillet's distances, takes " + std::to_string(8 - volume(flat)));
        std::set<std::string> a, b;
        for (const FaceRec& r : round.faces) a.insert(r.root);
        for (const FaceRec& r : flat.faces) b.insert(r.root);
        check(a == b, "its faces keep their names");
        Part back; std::string err;
        check(parseProject(serializeProject(p), back, &err) && serializeProject(back) == serializeProject(p), "a switched fillet saves and loads the same: " + err);
        check(switchBlend(p, "fillet1", &why) && serializeProject(p) == saved, "switched back, it's the part it was: " + why);
    }
    for (int type = 1; type < 4; ++type) for (Kind kind : {Kind::Fillet, Kind::Chamfer}) {
        if (kind == Kind::Chamfer && type == 1) continue;
        Part p; Feature f = blend("fillet1", kind, 0.2, {}); f.blendType = type; p.features.push_back(f);
        check(!switchBlend(p, "fillet1", &why) && !why.empty() && p.features[0].kind == kind, "a type with no match refuses and says why");
    }
}
static void pointTests() {
    std::puts("[P] Point features");
    auto ref = [](PlaneRef::Type t, const std::string& key, double x = 0, double y = 0, double z = 0) { PlaneRef r; r.type = t; r.key = key; r.hint[0] = x; r.hint[1] = y; r.hint[2] = z; return r; };
    auto pointOf = [](const Out& o, const std::string& id) -> const RefPoint* { for (const RefPoint& p : o.b.points) if (p.id == id) return &p; return nullptr; };
    auto add = [](Part& p, const std::string& id, std::vector<PlaneRef> refs) -> Feature& { Feature f; f.id = id; f.kind = Kind::Point; f.planeRefs = refs; p.features.push_back(f); return p.features.back(); };
    auto is = [&](const Out& o, const std::string& id, double x, double y, double z, const std::string& what) {
        const RefPoint* p = pointOf(o, id);
        check(p && std::hypot(p->at[0] - x, p->at[1] - y, p->at[2] - z) < 1e-7, what + (p ? ", got " + std::to_string(p->at[0]) + " " + std::to_string(p->at[1]) + " " + std::to_string(p->at[2]) : ", got none"));
    };
    {
        Part p;
        prim(p, "box1", Shape::Block, Op::Base, 0, 0, 0, 2, 4, 6);
        Out bare = make(p);
        Bnd_Box box;
        BRepBndLib::AddOptimal(bare.b.shape, box, false, false);
        double x0, y0, z0, x1, y1, z1;
        box.Get(x0, y0, z0, x1, y1, z1);
        const double scale = bare.b.resolved.scale;
        for (double* v : {&x0, &y0, &z0, &x1, &y1, &z1}) *v /= scale;
        const std::string front = face(p, "box1", "front"), right = face(p, "box1", "right"), top = face(p, "box1", "top"), upright = edgeKey(front, right);
        // Which way front faces: the upright edge's own axis says where it stands.
        Feature ax; ax.id = "axis1"; ax.kind = Kind::Axis; ax.planeRefs = {ref(PlaneRef::Edge, upright)};
        p.features.push_back(ax);
        p.variables.push_back({"w", "3"});
        Feature& placed = add(p, "point1", {});
        placed.x = 1; placed.y = 2; placed.exprs["z"] = "w * 2";
        add(p, "point2", {ref(PlaneRef::Edge, upright)});
        add(p, "point3", {ref(PlaneRef::Face, top)});
        add(p, "point4", {ref(PlaneRef::Plane, "0"), ref(PlaneRef::Plane, "1"), ref(PlaneRef::Plane, "2")});
        add(p, "point5", {ref(PlaneRef::Point, "refpoint|point1"), ref(PlaneRef::Plane, "0")});
        add(p, "point6", {ref(PlaneRef::Point, "refpoint|point1"), ref(PlaneRef::Point, kOriginKey)});
        add(p, "point7", {ref(PlaneRef::Axis, "axis1"), ref(PlaneRef::Face, top)});
        add(p, "point8", {ref(PlaneRef::Axis, "0"), ref(PlaneRef::Axis, "1")}).x = -1;
        add(p, "point9", {ref(PlaneRef::Point, "refpoint|point1"), ref(PlaneRef::Axis, "2")});
        add(p, "point10", {ref(PlaneRef::Point, edgeKey(front, top), x1, y0, z1)});
        Out o = make(p);
        healthy(o, "points on a box");
        const RefAxis* a = o.b.axes.empty() ? nullptr : &o.b.axes[0];
        check(a != nullptr, "the box's upright edge gives an axis");
        if (!a) return;
        is(o, "point1", 1, 2, 6, "a point by its coordinates, one from a variable");
        is(o, "point2", a->origin[0], a->origin[1], (z0 + z1) / 2, "a straight edge gives its middle");
        is(o, "point3", (x0 + x1) / 2, (y0 + y1) / 2, z1, "a flat face gives its middle");
        is(o, "point4", 0, 0, 0, "three planes meet in one point");
        is(o, "point5", 1, 2, 0, "a point lands on a plane");
        is(o, "point6", 0.5, 1, 3, "two points give their middle");
        is(o, "point7", a->origin[0], a->origin[1], z1, "a line meets a face's plane");
        is(o, "point8", -1, 0, 0, "two lines cross, then the offset moves it");
        is(o, "point9", 0, 0, 6, "a point lands on a line");
        const RefPoint* corner = pointOf(o, "point10");
        check(corner && std::abs(corner->at[2] - z1) < 1e-7 && std::abs(std::abs(corner->at[0]) - std::max(std::abs(x0), std::abs(x1))) < 1e-7, "a corner gives itself");
        Part back;
        std::string err;
        check(parseProject(serializeProject(p), back, &err) && serializeProject(back) == serializeProject(p), "points save and load: " + err);
    }
    {
        // What can't be worked out warns, and the part still builds.
        Part p;
        prim(p, "box1", Shape::Block, Op::Base, 0, 0, 0, 2, 4, 6);
        add(p, "point1", {ref(PlaneRef::Plane, "0"), ref(PlaneRef::Plane, "1")});
        add(p, "point2", {ref(PlaneRef::Point, "refpoint|gone")});
        add(p, "point3", {ref(PlaneRef::Axis, "2"), ref(PlaneRef::Axis, "2")});
        Out o = make(p);
        int warned = 0;
        for (const Issue& i : o.b.issues) for (const char* id : {"point1:", "point2:", "point3:"}) if (i.msg.rfind(id, 0) == 0) ++warned;
        check(o.b.ok && o.b.points.empty() && warned == 3, "points that can't be worked out only warn, got " + std::to_string(warned) + " warnings");
    }
    {
        // A round edge and a cylinder: the center, and halfway along the axis.
        StackOptions bare;
        bare.cone = false; // or the rim would be the cone's
        Part p = stack(bare);
        const std::string wall = face(p, "cylinder1", "wall"), top = face(p, "cylinder1", "top");
        add(p, "point1", {ref(PlaneRef::Edge, edgeKey(wall, top))});
        add(p, "point2", {ref(PlaneRef::Face, wall)});
        Out o = make(p);
        const RefPoint* rim = pointOf(o, "point1"); const RefPoint* mid = pointOf(o, "point2");
        check(rim && std::hypot(rim->at[0], rim->at[1]) < 1e-7, "a round edge gives its center");
        check(rim && mid && std::hypot(mid->at[0], mid->at[1]) < 1e-7 && mid->at[2] < rim->at[2] - 1e-3, "a cylinder gives the middle of its axis");
    }
    {
        // A sketch's circle centered on a point follows it, also through the rebuild cache, and so does a plane on it.
        Part p;
        Feature& at = add(p, "point1", {});
        at.x = 2; at.y = 1; at.z = 5;
        const std::vector<RefPoint> now = {{"point1", {2, 1, 5}}};
        const std::vector<RefPoint>* const was = useRefPoints(&now);
        Sketch s;
        s.id = "sketch1";
        s.plane = 0;
        const double near[3] = {2 * p.scale, 1 * p.scale, 5 * p.scale};
        const int center = skAddVertexRef(s, TopoDS_Shape(), {}, "refpoint|point1", near, p.scale);
        useRefPoints(was);
        check(center != 0, "a point feature comes into a sketch as a point");
        const int circle = skAddCircle(s, center, 0.5);
        skAddConstraint(s, ConType::Radius, circle, 0, 0.5);
        p.sketches.push_back(s);
        Feature e; e.id = "extrude1"; e.kind = Kind::Extrude; e.op = Op::Base; e.sketch = "sketch1"; e.c = 1;
        p.features.push_back(e);
        Feature pl; pl.id = "plane1"; pl.kind = Kind::Plane; pl.c = 0; pl.planeRefs = {ref(PlaneRef::Plane, "0"), ref(PlaneRef::Point, "refpoint|point1", 2, 1, 5)};
        p.features.push_back(pl);
        RebuildCache cache;
        for (double x : {2.0, 4.0, 4.0}) {
            p.features[0].x = x;
            const Build b = rebuild(p, &cache);
            check(b.ok && !b.shape.IsNull(), "an extrude on a point's sketch builds: " + b.error);
            if (!b.ok || b.shape.IsNull()) return;
            GProp_GProps props;
            BRepGProp::VolumeProperties(b.shape, props);
            const gp_XYZ c = props.CentreOfMass().XYZ() / p.scale;
            check(std::hypot(c.X() - x, c.Y() - 1) < 1e-6, "the circle follows the point to x " + std::to_string(x) + ", got " + std::to_string(c.X()) + " " + std::to_string(c.Y()));
            check(b.planes.size() == 1 && std::abs(b.planes[0].origin[2] - 5) < 1e-9, "a plane through the point is at its height");
        }
    }
}

// Points called by name: whichever point of that name is there answers, two or none only warn, and a reference by id never
// changes over.
static void namedPointTests() {
    std::puts("[N] Points by name");
    auto pointRef = [](const std::string& key) { PlaneRef r; r.type = PlaneRef::Point; r.key = key; return r; };
    auto feature = [](Part& p, const std::string& id, Kind kind) -> Feature& { Feature f; f.id = id; f.kind = kind; p.features.push_back(f); return p.features.back(); };
    auto warned = [](const Build& b, const std::string& text) { int n = 0; for (const Issue& i : b.issues) n += i.sev == Issue::Warn && i.msg.find(text) != std::string::npos; return n; };
    auto planeX = [](const Build& b) { return b.planes.empty() ? std::nan("") : b.planes[0].origin[0]; };
    {
        // Two sketches with a point P, at x 3 and x 7, each with its own extrude. A third sketch's circle and a plane call P.
        Part p;
        int points[2] = {0, 0};
        for (int k = 0; k < 2; ++k) {
            Sketch s;
            s.id = "sketch" + std::to_string(k + 1);
            s.plane = 0;
            skAddConstraint(s, ConType::Radius, skAddCircle(s, skAddPoint(s, 20.0 + 5 * k, 0), 1), 0, 1);
            points[k] = skAddPoint(s, k ? 7 : 3, 1);
            skAddConstraint(s, ConType::Fix, points[k], 0, k ? 7 : 3, 1);
            p.sketches.push_back(s);
        }
        Sketch user;
        user.id = "sketch3";
        user.plane = 0;
        const int center = skAddSketchPointRef(user, p.sketches[0], points[0], p.scale);
        skAddConstraint(user, ConType::Radius, skAddCircle(user, center, 0.5), 0, 0.5);
        skDetachRefPoints(user); // as loading does: the circle gets its own center, coincident with the reference
        p.sketches.push_back(user);
        for (int k = 1; k <= 2; ++k) { Feature& e = feature(p, "extrude" + std::to_string(k), Kind::Extrude); e.op = k == 1 ? Op::Base : Op::NewBody; e.sketch = "sketch" + std::to_string(k); e.c = 1; }
        Feature& e = feature(p, "extrude3", Kind::Extrude); e.op = Op::NewBody; e.sketch = "sketch3"; e.c = 1;
        PlaneRef flat; flat.type = PlaneRef::Plane; flat.key = "2";
        const std::string byId = "skpoint|sketch1|" + std::to_string(points[0]);
        Feature& pl = feature(p, "plane1", Kind::Plane); pl.c = 0; pl.planeRefs = {flat, pointRef(byId)};
        std::string why;
        check(renameSketchPoint(p, p.sketches[0], points[0], "P", &why) && renameSketchPoint(p, p.sketches[1], points[1], "P", &why), "two sketches can each have a point P: " + why);
        check(!renameSketchPoint(p, p.sketches[0], p.sketches[0].points[0].id, "P", &why), "one sketch can't have two points P");
        RebuildCache cache;
        auto circleX = [](const Build& b) { for (const Sketch& s : b.resolved.sketches) if (s.id == "sketch3") for (const SkRef& r : s.refs) if (const SkPoint* q = findPoint(s, r.point)) return q->x; return std::nan(""); };
        auto build = [&](bool first, bool second) { p.features[0].suppressed = !first; p.features[1].suppressed = !second; return rebuild(p, &cache); };
        auto at = [&](const Build& b, double circle, double plane, const std::string& what) {
            check(b.ok && std::abs(circleX(b) - circle) < 1e-9 && std::abs(planeX(b) - plane) < 1e-9, what + ", got " + std::to_string(circleX(b)) + " and " + std::to_string(planeX(b)) + " " + b.error);
        };
        at(build(true, false), 3, 3, "by id, with a name: the first P");
        at(build(false, true), 3, 3, "by id, with a name: still the first when only the second is there");
        p.sketches[2].refs[0].key = "named|P";
        p.features[3].planeRefs[1].key = "named|P";
        for (int round = 0; round < 2; ++round) { // twice: the second time through the cache
            at(build(true, false), 3, 3, "by name: the first configuration's P");
            at(build(false, true), 7, 7, "by name: the second configuration's P takes over");
        }
        const Build both = build(true, true), none = build(false, false);
        check(both.ok && both.planes.empty() && warned(both, "2 points are named P") == 2, "two points P: the sketch and the plane warn, got " + std::to_string(warned(both, "2 points are named P")));
        check(none.ok && none.planes.empty() && warned(none, "no point named P") == 2, "no point P: both warn, got " + std::to_string(warned(none, "no point named P")) + " " + none.error);
        check(both.ok && std::abs(circleX(both) - 3) < 1e-9, "with two points P the circle stays where it was, got " + std::to_string(circleX(both)));
        p.features[0].suppressed = false; p.features[1].suppressed = true;
        // Moving the point moves what calls it, through the cache too.
        for (SkConstraint& c : p.sketches[0].constraints) if (c.type == ConType::Fix && c.a == points[0]) c.value = 4;
        at(rebuild(p, &cache), 4, 4, "by name: the point moved");
        Part back;
        std::string err;
        const bool read = parseProject(serializeProject(p), back, &err);
        check(read && back.sketches.size() == 3 && back.sketches[0].pointNames[points[0]] == "P" && back.sketches[2].refs[0].key == "named|P", "named points save and load: " + err);
        std::istringstream a(serializeProject(p)), b(serializeProject(back));
        for (std::string x, y; std::getline(a, x) && std::getline(b, y);) if (x != y) { check(false, "saved again the same: " + x + " / " + y); break; }
        std::ofstream("build/named_points.anv", std::ios::binary) << serializeProject(p); // to open in the app
        // A rename while another P remains leaves the references on P; the last P takes them along; no name goes back to the id.
        check(renameSketchPoint(p, p.sketches[1], points[1], "Q", &why) && p.sketches[2].refs[0].key == "named|P", "renaming the other P leaves the references alone");
        check(renameSketchPoint(p, p.sketches[0], points[0], "R", &why) && p.sketches[2].refs[0].key == "named|R" && p.features[3].planeRefs[1].key == "named|R", "renaming the only P takes its references along");
        check(renameSketchPoint(p, p.sketches[0], points[0], "", &why) && p.sketches[2].refs[0].key == byId && p.features[3].planeRefs[1].key == byId, "taking the name off goes back to the point itself");
        at(rebuild(p, &cache), 4, 4, "and it stays where it was");
    }
    {
        // Point features sharing a name, as two configurations' own points, and the order in the tree.
        Part p;
        feature(p, "point1", Kind::Point).x = 2;
        feature(p, "point2", Kind::Point).x = 5;
        PlaneRef flat; flat.type = PlaneRef::Plane; flat.key = "2";
        Feature& pl = feature(p, "plane1", Kind::Plane); pl.c = 0; pl.planeRefs = {flat, pointRef("refpoint|point1")};
        std::string why;
        check(renameItem(p, p.features[0].name, "Hinge", &why) && renameItem(p, p.features[1].name, "Hinge", &why), "two point features can share a name: " + why);
        check(!renameItem(p, p.features[2].name, "Hinge", &why), "a plane can't take a point's name");
        check(exprToStored(p, exprToDisplay(p, "point2.x")) == "point2.x", "an expression on the second of them keeps to it");
        p.features[2].planeRefs[1].key = "named|Hinge";
        p.features[1].suppressed = true;
        check(std::abs(planeX(rebuild(p)) - 2) < 1e-9, "the plane is on the first point");
        p.features[1].suppressed = false; p.features[0].suppressed = true;
        check(std::abs(planeX(rebuild(p)) - 5) < 1e-9, "the plane goes to the second point");
        check(featureUses(p, p.features[2]) == std::set<std::string>{"point2"}, "the plane counts as using the point it goes by");
        check(!moveTreeItems(p, {"plane1"}, {}, 0, "", &why), "the plane can't move before that point");
        check(renameItem(p, p.features[1].name, "Pin", &why) && p.features[2].planeRefs[1].key == "named|Hinge", "a rename leaves the name to the point that keeps it");
        check(renameItem(p, p.features[0].name, "Pivot", &why) && p.features[2].planeRefs[1].key == "named|Pivot", "the last one renamed takes the reference along");
        const std::string saved = serializeProject(p);
        Part back;
        check(parseProject(saved, back, &why) && serializeProject(back) == saved, "by-name references save and load: " + why);
        // Names keep their spaces, and underscores only where one was typed.
        std::string& pin = p.features[0].name;
        check(renameItem(p, pin, " Hinge pin ", &why) && pin == "Hinge pin" && p.features[2].planeRefs[1].key == "named|Hinge pin", "a name keeps its space, and its references follow: " + pin);
        check(!renameItem(p, p.features[2].name, "Hinge_pin", &why), "a name that would read the same in an equation is refused");
        check(exprToDisplay(p, "2 * point1.x + 1") == "2 * Hinge pin.x + 1", "an equation shows the space");
        for (const char* typed : {"2 * Hinge pin.x + 1", "2 * Hinge_pin.x + 1"}) check(exprToStored(p, typed) == "2 * point1.x + 1", std::string("an equation takes ") + typed + ", got " + exprToStored(p, typed));
        check(exprToStored(p, "x@Hinge pin") == "point1.x", "and x@Hinge pin");
        renameItem(p, p.features[2].name, "pin", &why);
        check(exprToStored(p, "Hinge pin.x + pin.offset") == "point1.x + plane1.offset", "the longest name is taken first");
        auto again = [&](const std::string& text) { Part q; check(parseProject(text, q, &why) && serializeProject(q) == text, "names save and load the same: " + why); return q; };
        Part q = again(serializeProject(p));
        check(q.features[0].name == "Hinge pin" && q.features[2].planeRefs[1].key == "named|Hinge pin", "a space is saved");
        check(renameItem(p, pin, "Hinge_pin", &why) && again(serializeProject(p)).features[0].name == "Hinge_pin", "a typed underscore stays one: " + why);
        std::string old = serializeProject(p);
        old.erase(old.find("underscores\n"), 12); // as files from before had it
        check(parseProject(old, q, &why) && q.features[0].name == "Hinge pin" && q.features[2].planeRefs[1].key == "named|Hinge pin", "an older file's underscores are the spaces typed then");
    }
}

// A surface's thickness (Feature::thinMake): the wall, the original surface and the wall's sides, in any mix. Every mix is
// built, and each output measured on its own: the wall by its volume, a surface by its area.
static void thicknessTests() {
    std::puts("[T] Surface thickness");
    enum { W = Feature::kThinWall, O = Feature::kThinOriginal, S1 = Feature::kThinSide1, S2 = Feature::kThinSide2 };
    struct Got { double volume = 0, original = 0, side1 = 0, side2 = 0; int solids = 0, sheets = 0; bool ok = false; };
    auto measure = [](const Part& p) {
        Got g;
        const Build b = rebuild(p);
        g.ok = b.ok;
        if (!b.ok) { std::puts(("  " + b.error).c_str()); return g; }
        TopoDS_Shape solids, sheets;
        std::vector<FaceRec> solidFaces, sheetFaces;
        splitBodies(b.shape, b.faces, solids, solidFaces, sheets, sheetFaces);
        GProp_GProps v;
        if (!solids.IsNull()) { BRepGProp::VolumeProperties(solids, v); g.volume = v.Mass(); for (TopExp_Explorer e(solids, TopAbs_SOLID); e.More(); e.Next()) ++g.solids; }
        if (!sheets.IsNull()) for (TopExp_Explorer e(sheets, TopAbs_SHELL); e.More(); e.Next()) ++g.sheets;
        if (!sheets.IsNull()) for (TopExp_Explorer e(sheets, TopAbs_FACE, TopAbs_SHELL); e.More(); e.Next()) ++g.sheets;
        std::set<std::string> names;
        for (const FaceRec& r : sheetFaces) {
            GProp_GProps a;
            BRepGProp::SurfaceProperties(r.face, a);
            (r.root.find("/side1/") != std::string::npos ? g.side1 : r.root.find("/side2/") != std::string::npos ? g.side2 : g.original) += a.Mass();
        }
        for (const FaceRec& r : b.faces) g.ok = names.insert(r.id).second && g.ok; // every face has a name of its own
        return g;
    };
    auto near = [](double a, double b) { return std::abs(a - b) < 1e-3 * std::max(1.0, std::abs(b)); };
    auto told = [](const Got& g) { return "volume " + std::to_string(g.volume) + ", original " + std::to_string(g.original) + ", sides " + std::to_string(g.side1) + " " + std::to_string(g.side2) + ", " + std::to_string(g.solids) + " solids, " + std::to_string(g.sheets) + " sheets"; };
    // Each shape's expected values: the wall alone and its two sides, with thinSide 2 (half each way) and 0 (one side).
    auto every = [&](const std::string& what, Part p, size_t at, double volume, double original, double plus, double minus, double farSide, double oneVolume) {
        for (int side : {2, 0})
            for (int make = 1; make < 16; ++make) {
                if (!side && (make & S1) != 0 && (make & S2) == 0) continue; // on one side, either bit is the far side: S1 with S2, or S2 alone
                Feature& f = p.features[at];
                f.thin = true; f.thinSide = side; f.thinMake = make; f.surface = !(make & W);
                const Got g = measure(p);
                const bool two = side == 2, far = !two && (make & (S1 | S2));
                const double s1 = two ? (make & S1 ? plus : 0) : far ? farSide : 0, s2 = two && (make & S2) ? minus : 0;
                const int sheets = (make & O ? 1 : 0) + (s1 ? 1 : 0) + (s2 ? 1 : 0);
                check(g.ok && near(g.volume, make & W ? (two ? volume : oneVolume) : 0) && near(g.original, make & O ? original : 0) && near(g.side1, s1) && near(g.side2, s2) && g.solids == (make & W ? 1 : 0) && g.sheets == sheets,
                      what + (two ? ", both ways" : ", one side") + ", outputs " + std::to_string(make) + ": " + told(g));
            }
    };
    Sketch l; l.id = "sketch1"; // an open L, 2 along and 1 up
    l.points = {{1, 0, 0}, {2, 2, 0}, {3, 2, 1}};
    SkEntity a; a.id = 11; a.p0 = 1; a.p1 = 2;
    SkEntity c; c.id = 12; c.p0 = 2; c.p1 = 3;
    l.entities = {a, c};
    l.nextId = 100;
    Feature f; f.id = "shape1"; f.kind = Kind::Extrude; f.op = Op::Base; f.sketch = "sketch1"; f.c = 2; f.thickness = 0.1;
    Part p; p.sketches = {l}; p.features = {f};
    every("extruded L", p, 0, 3 * 0.1 * 2, 6, 5.8, 6.2, 5.6, 2.9 * 0.1 * 2); // half each way: 1.95 + 0.95 inside the corner, 2.05 + 1.05 outside; one side: 1.9 + 0.9
    {   // the corners: rounded outside, the wall and both its sides
        Part r = p; r.features[0].thin = true; r.features[0].thinSide = 2; r.features[0].thinCorner = 2; r.features[0].thinMake = W | S1 | S2;
        const Got g = measure(r);
        check(g.ok && near(g.side1 + g.side2, 5.8 + 2 * (3 + 3.14159265 / 2 * 0.05)) && g.sheets == 2, "a rounded corner's arc is part of its side: " + told(g));
    }
    {   // it combines as the wall does, and the surfaces stay apart
        Part q; q.sketches = {rectSketch(4, 4), l}; q.sketches[1].id = "sketch2";
        Feature box = f; box.c = 1;
        Feature cut = f; cut.id = "shape2"; cut.sketch = "sketch2"; cut.op = Op::Cut; cut.c = 1; cut.thin = true; cut.thinMake = W | O;
        q.features = {box, cut};
        const Got g = measure(q);
        const Got alone = [&] { Part k = q; k.features[1].thinMake = W; return measure(k); }();
        check(g.ok && alone.ok && near(g.volume, alone.volume) && alone.volume < 16 - 0.05 && near(g.original, 3), "a wall that cuts, with its original surface kept: " + told(g));
        Part m = q; m.features[1].op = Op::NewBody; m.features[1].c = 3;
        Feature pat; pat.id = "pattern1"; pat.kind = Kind::LinearPattern; pat.a = 3; pat.b = 6; pat.axis = 0; pat.patternTargets = {"shape2"};
        m.features.push_back(pat);
        const Got three = measure(m);
        check(three.ok && near(three.original, 27) && three.sheets == 3, "a pattern repeats the wall's surfaces with it: " + told(three));
        std::string err;
        Part again;
        check(parseProject(serializeProject(m), again, &err) && again.features[1].thinMake == (W | O) && serializeProject(again) == serializeProject(m), "the outputs survive saving: " + err);
    }
    {   // a line beside its axis, turned: a tube of radius 1 (0.95 to 1.05), 2 high
        Sketch s; s.id = "sketch1";
        s.points = {{1, 1, 0}, {2, 1, 2}, {3, 0, 0}, {4, 0, 2}};
        SkEntity wall; wall.id = 11; wall.p0 = 1; wall.p1 = 2;
        SkEntity axis; axis.id = 12; axis.p0 = 3; axis.p1 = 4;
        s.entities = {wall, axis};
        s.nextId = 100;
        const double pi = 3.14159265358979;
        for (int way : {0, 1}) { // up or down, so the two sides swap
            Part t; t.sketches = {s};
            if (way) std::swap(t.sketches[0].entities[0].p0, t.sketches[0].entities[0].p1);
            Feature r = f; r.kind = Kind::Revolve; r.axis = 12; r.a = 360;
            t.features = {r};
            t.features[0].thin = true; t.features[0].thinSide = 2; t.features[0].thinMake = 15;
            const Got g = measure(t);
            check(g.ok && near(g.volume, pi * (1.05 * 1.05 - 0.95 * 0.95) * 2) && near(g.original, 4 * pi) && near(std::max(g.side1, g.side2), 4 * pi * 1.05) && near(std::min(g.side1, g.side2), 4 * pi * 0.95) && g.sheets == 3,
                  "a turned line's wall, surface and sides: " + told(g));
        }
    }
    {   // a line swept straight, then lofted to its copy 2 above
        Sketch line; line.id = "sketch1";
        line.points = {{1, 0, 0}, {2, 3, 0}};
        SkEntity e; e.id = 11; e.p0 = 1; e.p1 = 2;
        line.entities = {e};
        line.nextId = 100;
        Sketch top = line; top.id = "sketch2"; top.offset = 2;
        Part t; t.sketches = {line, top};
        Feature loft = f; loft.kind = Kind::Loft; loft.sketch.clear(); loft.sections = {"sketch1", "sketch2"};
        t.features = {loft};
        every("lofted line", t, 0, 0.6, 6, 6, 6, 6, 0.6);
        Sketch path; path.id = "sketch2"; path.plane = 1;
        path.points = {{1, 0, 0}, {2, 0, 2}};
        path.entities = {e};
        path.nextId = 100;
        Part w; w.sketches = {line, path};
        Feature sweep = f; sweep.kind = Kind::Sweep; sweep.path = "sketch2";
        w.features = {sweep};
        every("swept line", w, 0, 0.6, 6, 6, 6, 6, 0.6);
    }
    {   // two ends and a draft: the wall leans, its sides with it, and the original says it stays straight
        Part d = p; Feature& k = d.features[0];
        k.thin = true; k.thinSide = 2; k.thinMake = 15; k.side2 = true; k.c2 = 1;
        const Got g = measure(d);
        check(g.ok && near(g.volume, 0.9) && near(g.original, 9) && near(g.side1 + g.side2, 18), "a second side goes through every output: " + told(g));
        k.draftOn = true; k.draftAngle = 1; // 5 would use up a wall this thin
        const Got tilted = measure(d);
        const Build b = rebuild(d);
        const bool said = std::any_of(b.issues.begin(), b.issues.end(), [](const Issue& i) { return i.msg.find("draft tilts") != std::string::npos; });
        check(tilted.ok && said && near(tilted.original, 9) && tilted.side1 > 0 && tilted.side2 > 0, "with a draft the sides follow the wall: " + told(tilted));
    }
    {   // the mesh of a mix is healthy
        Part d = p; Feature& k = d.features[0];
        k.thin = true; k.thinSide = 2; k.thinMake = 15;
        const Out o = make(d);
        check(o.b.ok && o.m.ok && o.c.closed() && o.c.boundaryEdges > 0, "the wall with all its surfaces has no bad edges: open " + std::to_string(o.c.openEdges) + ", more than two faces " + std::to_string(o.c.nonManifoldEdges) + ", flipped " + std::to_string(o.c.flippedEdges) + " " + o.b.error);
        std::string err;
        check(writeFbx(o.m, "build/thickness_all.fbx", &err), "thickness FBX: " + err); // not in samples: check_fbx counts its surfaces' open borders as faults
    }
}

static void axisTests() {
    std::puts("[A] Axes");
    auto ref = [](PlaneRef::Type t, const std::string& key) { PlaneRef r; r.type = t; r.key = key; return r; };
    auto axisOf = [](const Out& o, const std::string& id) -> const RefAxis* { for (const RefAxis& a : o.b.axes) if (a.id == id) return &a; return nullptr; };
    auto along = [](const RefAxis* a, double x, double y, double z) { return a && std::abs(std::abs(a->dir[0] * x + a->dir[1] * y + a->dir[2] * z) - 1) < 1e-9; };
    {
        // Where two planes meet: XY and XZ give the X axis.
        Part p = stack();
        Feature ax; ax.id = "axis1"; ax.kind = Kind::Axis; ax.planeRefs = {ref(PlaneRef::Plane, "0"), ref(PlaneRef::Plane, "1")};
        Feature edge; edge.id = "axis2"; edge.kind = Kind::Axis; edge.planeRefs = {ref(PlaneRef::Edge, edgeKey(face(p, "cube1", "front"), face(p, "cube1", "right")))};
        Feature round; round.id = "axis3"; round.kind = Kind::Axis; round.planeRefs = {ref(PlaneRef::Face, face(p, "cylinder1", "wall"))};
        p.features.push_back(ax); p.features.push_back(edge); p.features.push_back(round);
        Out o = make(p);
        healthy(o, "axes on the stack");
        const RefAxis* a1 = axisOf(o, "axis1");
        check(along(a1, 1, 0, 0) && std::abs(a1->origin[1]) < 1e-9 && std::abs(a1->origin[2]) < 1e-9, "the XY and XZ planes meet along the X axis");
        check(along(axisOf(o, "axis2"), 0, 0, 1), "a cube's upright edge gives an upright axis");
        const RefAxis* a3 = axisOf(o, "axis3");
        check(along(a3, 0, 0, 1) && std::hypot(a3->origin[0], a3->origin[1]) < 1e-9, "a cylinder's wall gives its own axis");
        // The project keeps them.
        Part back;
        std::string err;
        check(parseProject(serializeProject(p), back, &err) && serializeProject(back) == serializeProject(p), "axes save and load: " + err);
    }
    {
        // A revolve around an axis feature: a 1 x 2 rectangle against the Z axis makes a cylinder of radius 1 and height 2.
        for (int useFeature = 0; useFeature < 2; ++useFeature) {
            Part p;
            Sketch s = rectSketch(1, 2);
            s.plane = 1; // XZ
            p.sketches = {s};
            Feature ax; ax.id = "axis1"; ax.kind = Kind::Axis; ax.planeRefs = {ref(PlaneRef::Plane, "1"), ref(PlaneRef::Plane, "2")}; // XZ and YZ: the Z axis
            Feature rev; rev.id = "revolve1"; rev.kind = Kind::Revolve; rev.op = Op::Base; rev.sketch = "sketch1"; rev.a = 360;
            rev.planeRefs = {ref(PlaneRef::Axis, useFeature ? "axis1" : "2")};
            p.features = useFeature ? std::vector<Feature>{ax, rev} : std::vector<Feature>{rev};
            Out o = make(p);
            const std::string name = useFeature ? "revolve around an axis feature" : "revolve around the Z axis";
            healthy(o, name);
            const double twoPi = 2 * 3.14159265358979;
            check(std::abs(o.c.volume - twoPi) < 0.02 * twoPi, name + " has volume 2 pi, got " + std::to_string(o.c.volume)); // faceted, so a little under
        }
    }
    {
        // A circular pattern around the Z axis, picked as an axis.
        Part p;
        prim(p, "cube1", Shape::Block, Op::Base, 3, 0, 0, 1, 1, 1);
        Feature pat; pat.id = "circularpattern1"; pat.kind = Kind::CircularPattern; pat.a = 4; pat.b = 360; pat.axis = 0; // X, until the axis ref overrides it
        pat.planeRefs = {ref(PlaneRef::Axis, "2")};
        p.features.push_back(pat);
        Out o = make(p);
        healthy(o, "pattern around the Z axis");
        check(std::abs(o.c.volume - 4) < 1e-3, "four cubes around Z have volume 4, got " + std::to_string(o.c.volume));
    }
    {
        // A pattern repeats a fillet and a chamfer with the boss they round (the user couldn't repeat them), and a
        // round face's own axis (a temporary axis) works as an axis reference.
        Part p;
        prim(p, "base1", Shape::Block, Op::Base, 0, 0, 0, 6, 6, 1);
        prim(p, "cylinder1", Shape::Cylinder, Op::Union, 2, 0, 1, 0.4, 1);
        const std::string wall = face(p, "cylinder1", "wall"), top = face(p, "cylinder1", "top");
        Feature fl; fl.id = "fillet1"; fl.kind = Kind::Fillet; fl.radius = 0.1; fl.edges = {{wall, top}};
        Feature ch; ch.id = "chamfer1"; ch.kind = Kind::Chamfer; ch.radius = 0.1; ch.edges = {{wall, face(p, "base1", "top")}};
        p.features.push_back(fl);
        p.features.push_back(ch);
        Feature pat; pat.id = "circularpattern1"; pat.kind = Kind::CircularPattern; pat.a = 4; pat.b = 360;
        pat.planeRefs = {ref(PlaneRef::Axis, "2")};
        pat.patternTargets = {"cylinder1", "fillet1", "chamfer1"};
        p.features.push_back(pat);
        Feature round; round.id = "axis1"; round.kind = Kind::Axis; round.planeRefs = {ref(PlaneRef::Axis, std::string(kRoundAxisPrefix) + wall)};
        p.features.push_back(round);
        Out o = make(p);
        healthy(o, "pattern of a boss with its fillet and chamfer");
        int fillets = 0, chamfers = 0;
        std::set<std::string> roots;
        for (const FaceRec& r : o.b.faces) {
            if (!roots.insert(r.root).second) continue;
            if (r.feature == "fillet1") ++fillets;
            if (r.feature == "chamfer1") ++chamfers;
        }
        check(o.b.ok && fillets == 4 && chamfers == 4, "the pattern's four bosses are all filleted and chamfered: " + std::to_string(fillets) + " fillets, " + std::to_string(chamfers) + " chamfers. " + o.b.error);
        const RefAxis* a = axisOf(o, "axis1");
        check(along(a, 0, 0, 1) && a && std::abs(a->origin[0] - 2) < 1e-9 && std::abs(a->origin[1]) < 1e-9, "a cylinder's temporary axis is upright through its center");
        // A mirror repeats a blend too.
        Part m = p;
        m.features.erase(m.features.begin() + 3, m.features.end());
        Feature mir; mir.id = "mirror1"; mir.kind = Kind::Mirror; mir.planeRefs = {ref(PlaneRef::Plane, "2")}; mir.patternTargets = {"cylinder1", "fillet1"};
        m.features.push_back(mir);
        Out mo = make(m);
        int mirrored = 0;
        roots.clear();
        for (const FaceRec& r : mo.b.faces) if (roots.insert(r.root).second && r.feature == "fillet1") ++mirrored;
        check(mo.b.ok && mirrored == 2, "a mirror of a boss and its fillet rounds both: " + std::to_string(mirrored) + " fillets. " + mo.b.error);
    }
}

// Planes from three points or from an axis and a point, and a sketch following another sketch's point.
static void referenceTests() {
    std::puts("[R] References");
    auto ref = [](PlaneRef::Type t, const std::string& key, double x = 0, double y = 0, double z = 0) { PlaneRef r; r.type = t; r.key = key; r.hint[0] = x; r.hint[1] = y; r.hint[2] = z; return r; };
    auto planeOf = [](const Out& o, const std::string& id) -> const RefPlane* { for (const RefPlane& p : o.b.planes) if (p.id == id) return &p; return nullptr; };
    auto normalOf = [](const RefPlane* p, double n[3]) { n[0] = p->x[1] * p->y[2] - p->x[2] * p->y[1]; n[1] = p->x[2] * p->y[0] - p->x[0] * p->y[2]; n[2] = p->x[0] * p->y[1] - p->x[1] * p->y[0]; };
    {
        // The cube of stack() is 2 wide and centered, from z 0 to 2. An upright edge's two ends and the origin are
        // three points in an upright plane through the middle.
        Part p = stack();
        const std::string upright = edgeKey(face(p, "cube1", "front"), face(p, "cube1", "right"));
        Feature three; three.id = "plane1"; three.kind = Kind::Plane; three.c = 0;
        three.planeRefs = {ref(PlaneRef::Point, kOriginKey), ref(PlaneRef::Point, upright, 1, -1, 0), ref(PlaneRef::Point, upright, 1, -1, 2)};
        Feature axisAndPoint; axisAndPoint.id = "plane2"; axisAndPoint.kind = Kind::Plane; axisAndPoint.c = 0;
        axisAndPoint.planeRefs = {ref(PlaneRef::Axis, "2"), ref(PlaneRef::Point, upright, 1, -1, 2)};
        p.features.push_back(three); p.features.push_back(axisAndPoint);
        Out o = make(p);
        healthy(o, "planes from points and an axis");
        {
            const RefPlane* pl = planeOf(o, "plane1");
            double n[3] = {0, 0, 0};
            if (pl) normalOf(pl, n);
            const double through = pl ? n[0] * pl->origin[0] + n[1] * pl->origin[1] + n[2] * pl->origin[2] : 1;
            check(pl && std::abs(n[2]) < 1e-9 && std::abs(through) < 1e-9, "plane1 stands upright through the origin");
        }
        { // an axis and a point: normal to the axis, the point its origin (SolidWorks' Normal to curve, as the user asked)
            const RefPlane* pl = planeOf(o, "plane2");
            double n[3] = {0, 0, 0};
            if (pl) normalOf(pl, n);
            check(pl && std::abs(std::abs(n[2]) - 1) < 1e-9 && std::abs(pl->origin[0] - 1) < 1e-9 && std::abs(pl->origin[1] + 1) < 1e-9 && std::abs(pl->origin[2] - 2) < 1e-9,
                  "plane2, the Z axis and a top corner, lies flat through the corner");
        }
    }
    {
        // Both ends of an upright edge fall on one spot of a sketch on XY. Each is a reference of its own that knows its
        // height, so the view can light the one that was picked (the user couldn't tell which they had).
        Part p = stack();
        Out o = make(p);
        const std::string front = face(p, "cube1", "front"), right = face(p, "cube1", "right"), upright = edgeKey(front, right);
        const double m = o.b.resolved.scale, low[3] = {m, -m, 0}, high[3] = {m, -m, 2 * m};
        Sketch s;
        s.id = "sketch1"; s.plane = 0;
        auto pick = [&](const std::string& key, const double* at) { return skAddVertexRef(s, o.b.shape, o.b.faces, key, at, m); };
        auto heightOf = [&](int point) {
            for (const SkRef& r : s.refs) if (r.point == point) {
                const std::vector<double> h = skRefHeights(s, r.key, 1, -1, o.b.shape, o.b.faces, m);
                if (h.size() == 1) return h[0];
                if (r.level >= 0 && r.level < (int)h.size()) return h[r.level];
            }
            return std::nan("");
        };
        const int top = pick(upright, high), bottom = pick(upright, low);
        check(top && bottom && top != bottom, "stacked corners: two references");
        check(std::abs(heightOf(top) - 2) < 1e-9 && std::abs(heightOf(bottom)) < 1e-9, "stacked corners: each knows its height, got " + std::to_string(heightOf(top)) + " and " + std::to_string(heightOf(bottom)));
        check(pick(upright, high) == top && pick(edgeKey(front, face(p, "cube1", "top")), high) == top, "stacked corners: the same corner again, also through another edge, is the same reference");
        Part saved = p, back;
        saved.sketches.push_back(s);
        std::string err;
        check(parseProject(serializeProject(saved), back, &err) && back.sketches.back().refs.size() == 2 && back.sketches.back().refs[0].level == 1 && back.sketches.back().refs[1].level == 0, "stacked corners: saved and read back: " + err);
        for (SkRef& r : s.refs) r.level = -1; // as an older file
        check(pick(upright, high) == top && std::abs(heightOf(top) - 2) < 1e-9, "stacked corners: picking an older file's again says which it is");
    }
    {
        // An edge and a plane, as SolidWorks' At angle (the user couldn't pick them together): through the cube's top front
        // edge (along X at y -1, z 2) and the XY plane. 90 degrees stands square to XY, at y -1; 0 lies flat at z 2;
        // 45 leans halfway. A temporary axis works as the line too: the cylinder's, with the Front plane.
        Part p = stack();
        const std::string edge = edgeKey(face(p, "cube1", "front"), face(p, "cube1", "top"));
        Feature square; square.id = "plane1"; square.kind = Kind::Plane; square.c = 0; square.tiltDeg = 90;
        square.planeRefs = {ref(PlaneRef::Edge, edge, 0, -1, 2), ref(PlaneRef::Plane, "0")};
        Feature level = square; level.id = "plane2"; level.tiltDeg = 0;
        Feature lean = square; lean.id = "plane3"; lean.tiltDeg = 45;
        Feature onAxis; onAxis.id = "plane4"; onAxis.kind = Kind::Plane; onAxis.c = 0; onAxis.tiltDeg = 90;
        onAxis.planeRefs = {ref(PlaneRef::Axis, std::string(kRoundAxisPrefix) + face(p, "cylinder1", "wall")), ref(PlaneRef::Plane, "1")};
        p.features.push_back(square); p.features.push_back(level); p.features.push_back(lean); p.features.push_back(onAxis);
        Out o = make(p);
        double n1[3] = {0, 0, 0}, n2[3] = {0, 0, 0}, n3[3] = {0, 0, 0}, n4[3] = {0, 0, 0};
        const RefPlane* p1 = planeOf(o, "plane1"); const RefPlane* p2 = planeOf(o, "plane2"); const RefPlane* p3 = planeOf(o, "plane3"); const RefPlane* p4 = planeOf(o, "plane4");
        if (p1) normalOf(p1, n1);
        if (p2) normalOf(p2, n2);
        if (p3) normalOf(p3, n3);
        if (p4) normalOf(p4, n4);
        check(p1 && std::abs(std::abs(n1[1]) - 1) < 1e-9 && std::abs(p1->origin[1] + 1) < 1e-9, "an edge and a plane at 90 degrees: square to it, through the edge");
        check(p2 && std::abs(std::abs(n2[2]) - 1) < 1e-9 && std::abs(p2->origin[2] - 2) < 1e-9, "an edge and a plane at 0 degrees: parallel to it, through the edge");
        check(p3 && std::abs(std::abs(n3[1]) - std::sqrt(0.5)) < 1e-9 && std::abs(std::abs(n3[2]) - std::sqrt(0.5)) < 1e-9, "an edge and a plane at 45 degrees leans halfway");
        check(p4 && std::abs(std::abs(n4[0]) - 1) < 1e-9 && std::abs(p4->origin[0]) < 1e-9, "a temporary axis and the Front plane at 90 degrees: the YZ plane through the axis");
        Part back;
        std::string err;
        check(parseProject(serializeProject(p), back, &err) && serializeProject(back) == serializeProject(p), "an angled plane saves and loads: " + err);
    }
    {
        // A plane on XY faces up; reversed, it faces down, and the setting survives saving.
        Part p = stack();
        Feature up; up.id = "plane1"; up.kind = Kind::Plane; up.c = 0; up.planeRefs = {ref(PlaneRef::Plane, "0")};
        Feature down = up; down.id = "plane2"; down.flipNormal = true;
        p.features.push_back(up); p.features.push_back(down);
        Out o = make(p);
        double a[3] = {0, 0, 0}, b[3] = {0, 0, 0};
        if (const RefPlane* pl = planeOf(o, "plane1")) normalOf(pl, a);
        if (const RefPlane* pl = planeOf(o, "plane2")) normalOf(pl, b);
        check(a[2] > 0.999 && b[2] < -0.999, "Reverse normal turns a plane to face the other way: " + std::to_string(a[2]) + ", " + std::to_string(b[2]));
        Part again;
        std::string err;
        check(parseProject(serializeProject(p), again, &err) && findFeature(again, "plane2") && findFeature(again, "plane2")->flipNormal, "a reversed normal survives saving: " + err);
    }
    {
        // Tangent to the stack's upright cylinder (radius 0.6 on the Z axis) and parallel to the Front plane: it touches
        // the cylinder's front at y -0.6, facing away from it; on the other side, its back at y 0.6. The XY plane is
        // square to the cylinder's axis, so no plane parallel to it can be tangent: that one only warns.
        Part p = stack();
        const std::string wall = face(p, "cylinder1", "wall");
        Feature front; front.id = "plane1"; front.kind = Kind::Plane; front.c = 0; front.planeRefs = {ref(PlaneRef::Face, wall), ref(PlaneRef::Plane, "1")};
        Feature back = front; back.id = "plane2"; back.otherSide = true;
        Feature flat = front; flat.id = "plane3"; flat.planeRefs = {ref(PlaneRef::Face, wall), ref(PlaneRef::Plane, "0")};
        p.features.push_back(front); p.features.push_back(back); p.features.push_back(flat);
        Out o = make(p);
        healthy(o, "planes tangent to a cylinder");
        double a[3] = {0, 0, 0}, b[3] = {0, 0, 0};
        const RefPlane* pa = planeOf(o, "plane1");
        const RefPlane* pb = planeOf(o, "plane2");
        if (pa) normalOf(pa, a);
        if (pb) normalOf(pb, b);
        check(pa && pa->tangent && a[1] < -0.999 && std::abs(pa->origin[1] + 0.6) < 1e-9 && std::abs(pa->origin[0]) < 1e-9,
              "tangent to a cylinder and parallel to Front, it touches the cylinder's front: y " + std::to_string(pa ? pa->origin[1] : 0));
        check(pb && pb->tangent && b[1] > 0.999 && std::abs(pb->origin[1] - 0.6) < 1e-9, "on the other side, it touches the cylinder's back: y " + std::to_string(pb ? pb->origin[1] : 0));
        check(!planeOf(o, "plane3"), "a plane square to a cylinder's axis can't be tangent to it");
        Part again;
        std::string err;
        check(parseProject(serializeProject(p), again, &err) && findFeature(again, "plane2") && findFeature(again, "plane2")->otherSide, "the tangent side survives saving: " + err);
    }
    {
        // SolidWorks' relations, each set by hand, on the stack: a cube from -1 to 1 with its top at 2, and an upright
        // cylinder of radius 0.6 on the Z axis.
        Part p = stack();
        const std::string wall = face(p, "cylinder1", "wall"), top = face(p, "cube1", "top"), front = face(p, "cube1", "front");
        const std::string edge = edgeKey(front, top); // along X, at y -1, z 2
        auto with = [&](PlaneRef r, int rel) { r.rel = rel; return r; };
        auto solve = [&](std::vector<PlaneRef> refs, double tilt = 90, bool other = false) {
            Part q = p;
            Feature f; f.id = "plane1"; f.kind = Kind::Plane; f.c = 0; f.tiltDeg = tilt; f.otherSide = other; f.planeRefs = refs;
            q.features.push_back(f);
            Part back;
            std::string err;
            check(parseProject(serializeProject(q), back, &err) && serializeProject(back) == serializeProject(q), "a plane's relations save and load: " + err);
            return make(q);
        };
        // Whether the plane came out with this normal (either way round) and goes through this point.
        auto is = [&](const Out& o, gp_XYZ n, gp_XYZ at, const std::string& what) {
            const RefPlane* pl = planeOf(o, "plane1");
            double m[3] = {0, 0, 0};
            if (pl) normalOf(pl, m);
            const gp_XYZ got(m[0], m[1], m[2]);
            const double off = pl ? (gp_XYZ(pl->origin[0], pl->origin[1], pl->origin[2]) - at).Dot(n.Normalized()) : 0;
            check(pl && std::abs(std::abs(got.Dot(n.Normalized())) - 1) < 1e-9 && std::abs(off) < 1e-9, what + ": normal " + std::to_string(m[0]) + " " + std::to_string(m[1]) + " " + std::to_string(m[2]) + ", off by " + std::to_string(off));
        };
        auto none = [&](const Out& o, const std::string& what) { check(!planeOf(o, "plane1") && !o.b.issues.empty(), what + " leaves no single plane, and says so"); };
        const PlaneRef origin = ref(PlaneRef::Point, kOriginKey), line = ref(PlaneRef::Edge, edge, 0, -1, 2);
        const PlaneRef xy = ref(PlaneRef::Plane, "0"), xz = ref(PlaneRef::Plane, "1"), yz = ref(PlaneRef::Plane, "2");
        is(solve({with(line, PlaneRef::Coincident), origin}), {0, 2, 1}, {0, 0, 0}, "an edge, Coincident, and a point: the plane through both");
        is(solve({line, origin}), {1, 0, 0}, {0, 0, 0}, "an edge and a point left alone: square to the edge, through the point");
        is(solve({xy, xz, origin}), {1, 0, 0}, {0, 0, 0}, "two planes and a point: square to both, through it");
        is(solve({with(xy, PlaneRef::Perpendicular), line}), {0, 1, 0}, {0, -1, 0}, "square to a plane, through an edge");
        is(solve({with(xy, PlaneRef::Angle), ref(PlaneRef::Axis, "0")}, 30), {0, 0.5, std::sqrt(0.75)}, {0, 0, 0}, "through the X axis at 30 degrees");
        is(solve({with(xy, PlaneRef::Parallel), line}), {0, 0, 1}, {0, 0, 2}, "parallel to a plane, through an edge");
        is(solve({xz, yz}), {1, -1, 0}, {0, 0, 0}, "between two crossing planes");
        is(solve({xz, yz}, 90, true), {1, 1, 0}, {0, 0, 0}, "the other way between two crossing planes");
        is(solve({ref(PlaneRef::Face, wall), with(xz, PlaneRef::Perpendicular)}), {1, 0, 0}, {-0.6, 0, 0}, "tangent to a cylinder and square to a plane");
        is(solve({ref(PlaneRef::Face, wall), with(xz, PlaneRef::Angle)}, 90, true), {1, 0, 0}, {0.6, 0, 0}, "its other side");
        PlaneRef view = with(origin, PlaneRef::Screen);
        view.view[0] = 1; view.view[1] = 2; view.view[2] = 2;
        is(solve({view}), {1, 2, 2}, {0, 0, 0}, "parallel to the screen, through a point");
        none(solve({origin}), "one point");
        none(solve({ref(PlaneRef::Face, wall)}), "a cylinder alone");
        none(solve({with(xy, PlaneRef::Parallel)}), "a plane, Parallel, with nothing to go through");
        none(solve({with(xy, PlaneRef::Parallel), with(xz, PlaneRef::Parallel), origin}), "parallel to two crossing planes");
        none(solve({with(xy, PlaneRef::Coincident), line}), "in a plane and through an edge above it");
    }
    {
        // Curved faces and curves: tangent to a sphere at a point of it and level with a plane, tangent to a cone, and the
        // plane a circle lies in.
        Part p;
        prim(p, "sphere1", Shape::Sphere, Op::Base, 0, 0, 0, 1);
        Out built = make(p);
        std::string ball;
        for (const FaceRec& r : built.b.faces) ball = r.root;
        Feature f; f.id = "plane1"; f.kind = Kind::Plane; f.c = 0;
        Sketch s = rectSketch(2, 1);
        s.offset = 3;
        p.sketches.push_back(s);
        for (const SkPoint& corner : {s.points[0], s.points[2]}) { // over the sphere's pole, and off to the side
        Part p2 = p;
        f.planeRefs = {ref(PlaneRef::Face, ball), ref(PlaneRef::Point, std::string(kSketchPointPrefix) + s.id + "|" + std::to_string(corner.id))};
        Feature level = f; level.id = "plane2"; level.planeRefs = {ref(PlaneRef::Face, ball), ref(PlaneRef::Plane, "0")};
        p2.features.push_back(f); p2.features.push_back(level);
        Out o = make(p2);
        const RefPlane* a = planeOf(o, "plane1"); const RefPlane* b = planeOf(o, "plane2");
        const gp_XYZ middle(0, 0, 0), to = gp_XYZ(corner.x, corner.y, 3) - middle;
        double n[3] = {0, 0, 0};
        if (a) normalOf(a, n);
        check(a && std::abs(std::abs(gp_XYZ(n[0], n[1], n[2]).Dot(to.Normalized())) - 1) < 1e-7 && std::abs((gp_XYZ(a->origin[0], a->origin[1], a->origin[2]) - middle).Modulus() - 1) < 1e-7, "tangent to a sphere where a point lands on it: normal " + std::to_string(n[0]) + " " + std::to_string(n[1]) + " " + std::to_string(n[2]) + (o.b.issues.empty() ? "" : ", " + o.b.issues[0].msg));
        if (b) normalOf(b, n);
        check(b && std::abs(n[2]) > 1 - 1e-9 && std::abs(b->origin[2] - 1) < 1e-9, "tangent to a sphere, parallel to a plane: its top");
        }

        double n[3] = {0, 0, 0};
        StackOptions bare;
        bare.cone = false; // it would cover the cylinder's end
        Part q = stack(bare);
        Feature ring; ring.id = "plane1"; ring.kind = Kind::Plane; ring.c = 0;
        const std::string cap = face(q, "cylinder1", "top"), wall = face(q, "cylinder1", "wall");
        ring.planeRefs = {ref(PlaneRef::Edge, edgeKey(cap, wall))};
        q.features.push_back(ring);
        Out r = make(q);
        const RefPlane* c = planeOf(r, "plane1");
        if (c) normalOf(c, n);
        check(c && std::abs(n[2]) > 1 - 1e-9 && std::abs(c->origin[0]) < 1e-9 && std::abs(c->origin[1]) < 1e-9, "a circle's edge alone gives the plane it lies in, at its center: normal " + std::to_string(n[0]) + " " + std::to_string(n[1]) + " " + std::to_string(n[2]) + (c ? ", origin " + std::to_string(c->origin[0]) + " " + std::to_string(c->origin[1]) : "") + (r.b.issues.empty() ? "" : ", " + r.b.issues[0].msg));

        Part k;
        prim(k, "cone1", Shape::Cone, Op::Base, 0, 0, 0, 1, 0.5, 1);
        std::string side;
        Out cone = make(k);
        for (const FaceRec& fr : cone.b.faces) if (BRepAdaptor_Surface(fr.face).GetType() == GeomAbs_Cone) side = fr.root;
        Feature lean; lean.id = "plane1"; lean.kind = Kind::Plane; lean.c = 0;
        lean.planeRefs = {ref(PlaneRef::Face, side), ref(PlaneRef::Plane, "1")};
        lean.planeRefs[1].rel = PlaneRef::Perpendicular;
        k.features.push_back(lean);
        Out t = make(k);
        const RefPlane* d = planeOf(t, "plane1");
        if (d) normalOf(d, n);
        // Its slope is 0.5 out over 1 up, so the tangent plane's normal is (1, 0, 0.5) and it touches the base circle at x 1.
        const double len = std::sqrt(1.25);
        const double height = t.b.faces.empty() ? 0 : [&] { Bnd_Box box; BRepBndLib::Add(t.b.shape, box); double x0, y0, z0, x1, y1, z1; box.Get(x0, y0, z0, x1, y1, z1); return z0 + box.GetGap(); }();
        const double reach = d ? (d->origin[0] * n[0] + d->origin[2] * n[2] - height * n[2]) / (std::abs(n[0]) < 1e-9 ? 1 : n[0]) : 0;
        check(d && std::abs(std::abs(n[0]) - 1 / len) < 1e-9 && std::abs(n[1]) < 1e-9 && std::abs(std::abs(reach) - 1) < 1e-6, "tangent to a cone and square to a plane: it touches the base circle, reaching " + std::to_string(reach));
    }
    {
        // Planes from a sketch's own points and lines: a line and a point of a sketch on XY lie in XY, so the plane
        // through them is XY; three of its points the same. Moving the sketch up moves both planes with it.
        Part p = stack();
        Sketch s = rectSketch(2, 1);
        s.offset = 3;
        int line = 0;
        for (const SkEntity& e : s.entities) if (e.type == SkType::Line) { line = e.id; break; }
        const SkEntity* l = findEntity(s, line);
        int other = 0;
        for (const SkPoint& q : s.points) if (q.id != l->p0 && q.id != l->p1) { other = q.id; break; }
        std::vector<int> three;
        for (const SkPoint& q : s.points) if ((int)three.size() < 3) three.push_back(q.id);
        p.sketches.push_back(s);
        const std::string pointKey = std::string(kSketchPointPrefix) + s.id + "|";
        Feature byLine; byLine.id = "plane1"; byLine.kind = Kind::Plane; byLine.c = 0;
        byLine.planeRefs = {ref(PlaneRef::Edge, std::string(kSketchCurvePrefix) + s.id + "|" + std::to_string(line)), ref(PlaneRef::Point, pointKey + std::to_string(other))};
        Feature byPoints; byPoints.id = "plane2"; byPoints.kind = Kind::Plane; byPoints.c = 0;
        for (int id : three) byPoints.planeRefs.push_back(ref(PlaneRef::Point, pointKey + std::to_string(id)));
        // A point and a plane: parallel to Front (XZ), through the sketch's point.
        Feature byPlane; byPlane.id = "plane3"; byPlane.kind = Kind::Plane; byPlane.c = 0;
        byPlane.planeRefs = {ref(PlaneRef::Point, pointKey + std::to_string(other)), ref(PlaneRef::Plane, "1")};
        const SkPoint* q = findPoint(s, other);
        const double qy = q ? q->y : 0;
        p.features.push_back(byLine); p.features.push_back(byPoints); p.features.push_back(byPlane);
        for (double height : {3.0, 5.0}) {
            p.sketches.back().offset = height;
            Out o = make(p);
            { // three points: in the sketch
                const RefPlane* pl = planeOf(o, "plane2");
                double n[3] = {0, 0, 0};
                if (pl) normalOf(pl, n);
                check(pl && std::abs(std::abs(n[2]) - 1) < 1e-9 && std::abs(pl->origin[2] - height) < 1e-9, "plane2 from a sketch's points lies in it, at height " + std::to_string(height));
            }
            { // a line and a point: normal to the line, the point its origin
                const RefPlane* pl = planeOf(o, "plane1");
                double n[3] = {0, 0, 0};
                if (pl) normalOf(pl, n);
                const SkPoint* a = findPoint(s, l->p0); const SkPoint* b = findPoint(s, l->p1); const SkPoint* at = findPoint(s, other);
                const double dx = b->x - a->x, dy = b->y - a->y, len = std::hypot(dx, dy);
                check(pl && std::abs(std::abs(n[0] * dx + n[1] * dy) / len - 1) < 1e-9 && std::abs(pl->origin[0] - at->x) < 1e-9 && std::abs(pl->origin[1] - at->y) < 1e-9 && std::abs(pl->origin[2] - height) < 1e-9,
                      "a sketch line and point make the plane normal to the line, at the point, height " + std::to_string(height));
            }
            const RefPlane* pl = planeOf(o, "plane3");
            double n[3] = {0, 0, 0};
            if (pl) normalOf(pl, n);
            check(pl && std::abs(std::abs(n[1]) - 1) < 1e-9 && std::abs(pl->origin[1] - qy) < 1e-9 && std::abs(pl->origin[2] - height) < 1e-9,
                  "a sketch point and Front make a plane parallel to Front through the point, at height " + std::to_string(height));
        }
    }
    {
        // A point of sketch2 fixed to a corner of sketch1, which follows it when sketch1 grows.
        Sketch s1 = rectSketch(2, 1);
        Sketch s2;
        s2.id = "sketch2";
        s2.plane = 0;
        s2.offset = 3; // above it
        const int point = skAddSketchPointRef(s2, s1, 3, 1);
        const SkPoint* at = findPoint(s2, point);
        check(at && std::abs(at->x - 2) < 1e-9 && std::abs(at->y - 1) < 1e-9, "a point of another sketch lands right above it");
        s1.constraints[5].value = 5; // its width
        solveSketch(s1);
        std::vector<Sketch> both = {s1, s2};
        skUpdateRefs(s2, TopoDS_Shape(), {}, 1, nullptr, &both);
        at = findPoint(s2, point);
        check(at && std::abs(at->x - 5) < 1e-7, "the point follows the other sketch, x " + std::to_string(at ? at->x : -1));
        // Its line too: the rectangle's right side, now at x 5, comes in as a construction line that follows it.
        const int line = skAddSketchCurveRef(s2, s1, 12, 1);
        const SkEntity* e = findEntity(s2, line);
        check(e && e->construction && e->type == SkType::Line, "another sketch's line comes in as a construction line");
        s1.constraints[5].value = 3;
        solveSketch(s1);
        both = {s1, s2};
        skUpdateRefs(s2, TopoDS_Shape(), {}, 1, nullptr, &both);
        const SkPoint* end = e ? findPoint(s2, findEntity(s2, line)->p0) : nullptr;
        check(end && std::abs(end->x - 3) < 1e-7, "the line follows the other sketch, x " + std::to_string(end ? end->x : -1));
        // A circle seen edge-on comes in as a line from side to side.
        Sketch upright;
        upright.id = "sketch3";
        upright.plane = 1;
        Sketch round;
        round.id = "sketch4";
        skAddCircle(round, skAddPoint(round, 0, 0), 1);
        const SkEntity* flat = findEntity(upright, skAddSketchCurveRef(upright, round, round.entities[0].id, 1));
        check(flat && flat->type == SkType::Line, "a circle seen edge-on comes in as a line");
        if (flat) {
            const SkPoint* a = findPoint(upright, flat->p0); const SkPoint* b = findPoint(upright, flat->p1);
            check(std::abs(std::hypot(a->x - b->x, a->y - b->y) - 2) < 1e-9, "as long as the circle is wide");
        }
        { // where it goes through the plane: two points, which follow its size and stay on their own sides
            upright.offset = 0.6;
            const int one = skAddPierceRef(upright, round, round.entities[0].id, 0, 1), two = skAddPierceRef(upright, round, round.entities[0].id, 1, 1);
            check(one && two && one != two, "a circle goes through an upright plane at two points");
            auto where = [&](int id) { const SkPoint* p = findPoint(upright, id); double w[3] = {}; if (p) sketchToWorld(upright, p->x, p->y, 1, w); return gp_XYZ(w[0], w[1], w[2]); };
            const gp_XYZ first = where(one), second = where(two);
            check(std::abs(first.Modulus() - 1) < 1e-9 && std::abs(first.Z()) < 1e-9 && std::abs((first - second).Modulus() - 1.6) < 1e-9, "both on the circle, 1.6 apart");
            round.entities[0].r = 2;
            std::vector<Sketch> all = {round, upright};
            std::vector<std::string> missing;
            skUpdateRefs(upright, TopoDS_Shape(), {}, 1, &missing, &all);
            check(missing.empty() && std::abs(where(one).Modulus() - 2) < 1e-9 && (where(one) - where(two)).Dot(first - second) > 0, "they follow the circle, each on its own side");
            check(solveSketch(upright).ok, "the sketch that uses them solves");
            all[0].entities[0].r = 0.5;
            skUpdateRefs(upright, TopoDS_Shape(), {}, 1, &missing, &all);
            check(missing.size() == 2, "a circle that no longer reaches the plane is reported");
            Sketch bow; // the half of that circle on the side of +Y, in its own coordinates
            bow.id = "sketch6";
            skAddArc(bow, skAddPoint(bow, 0, 0), skAddPoint(bow, 2, 0), skAddPoint(bow, -2, 0));
            Sketch across; across.id = "sketch7"; across.plane = 2; // it goes through once
            double u, v;
            const int meets = (skPierce(across, bow, bow.entities[0].id, 0, 1, u, v) ? 1 : 0) + (skPierce(across, bow, bow.entities[0].id, 1, 1, u, v) ? 1 : 0);
            check(meets == 1, "half a circle goes through a plane across it once, not " + std::to_string(meets));
            Sketch level; level.id = "sketch8"; level.offset = 1;
            const SkEntity* whole = findEntity(level, skAddSketchCurveRef(level, bow, bow.entities[0].id, 1));
            check(whole && whole->type == SkType::Circle && std::abs(whole->r - 2) < 1e-9, "an arc comes in as its circle");
            round.entities[0].r = 1;
        }
        // At 60 degrees it comes in as an ellipse: long radius 1 along where the planes meet, short radius 0.5.
        Sketch tilted;
        tilted.id = "sketch5";
        tilted.plane = 3;
        const double c60 = 0.5, s60 = std::sqrt(3.0) / 2;
        tilted.origin[0] = tilted.origin[1] = tilted.origin[2] = 0;
        tilted.xdir[0] = 1; tilted.xdir[1] = 0; tilted.xdir[2] = 0;
        tilted.ydir[0] = 0; tilted.ydir[1] = c60; tilted.ydir[2] = s60;
        const int oval = skAddSketchCurveRef(tilted, round, round.entities[0].id, 1);
        const SkEntity* el = findEntity(tilted, oval);
        const SkPoint* elA = el ? findPoint(tilted, el->p0) : nullptr;
        const SkPoint* elB = el ? findPoint(tilted, el->p1) : nullptr;
        check(el && el->type == SkType::Ellipse && std::abs(el->r - 0.5) < 1e-9 && elA && elB && std::abs(std::hypot(elB->x - elA->x, elB->y - elA->y) - 1) < 1e-9,
              "a circle from a sketch at 60 degrees comes in as an ellipse of radii 1 and 0.5");
        round.entities[0].r = 2;
        std::vector<Sketch> pair = {round, tilted};
        skUpdateRefs(tilted, TopoDS_Shape(), {}, 1, nullptr, &pair);
        el = findEntity(tilted, oval);
        check(el && std::abs(el->r - 1) < 1e-9, "the ellipse follows the circle's radius, short radius " + std::to_string(el ? el->r : -1));
    }
}

static void regressions() {
    std::puts("[G] Regression parts");
    namespace fs = std::filesystem;
    std::error_code ec;
    int count = 0;
    for (const auto& entry : fs::directory_iterator("tests/regress", ec)) {
        if (entry.path().extension() != ".anv") continue;
        ++count;
        std::string name = entry.path().stem().string(), err;
        Part p;
        check(loadProject(entry.path().string(), p, &err), name + ": " + err);
        Out o = make(p);
        if (!o.b.ok) { check(!o.b.error.empty(), name + ": rejected without a reason"); std::printf("  %-34s rejected: %s\n", name.c_str(), o.b.error.c_str()); continue; }
        healthy(o, name);
    }
    check(count > 0, "regression folder has parts, so run this from the project root");
    std::printf("  %d parts\n", count);
}

// A build that starts from the cache must be the build from scratch: same result or the same rejection, the same mesh
// to the byte. On every regression part and tests/parts, unchanged, then with a point moved in each sketch, then back.
// Every part in the test folders, or every `of`-th from `slice`: each is built some 28 times over, so the slices run side by side.
static void rebuildCacheTests(int slice, int of) {
    std::puts("[C] Rebuild cache");
    namespace fs = std::filesystem;
    std::error_code ec;
    int parts = 0, compared = 0, differ = 0, reusedSome = 0;
    std::vector<fs::path> files;
    for (const char* dir : {"tests/regress", "tests/parts"}) for (const auto& entry : fs::directory_iterator(dir, ec)) if (entry.path().extension() == ".anv") files.push_back(entry.path());
    std::sort(files.begin(), files.end());
    struct Fresh { Build b; uint64_t mesh = 0; };
    auto afresh = [](const Part& p) { Fresh f{rebuild(p)}; if (f.b.ok) f.mesh = meshHash(buildMesh(p, f.b)); return f; };
    auto same = [&](const Part& p, const Fresh& from, RebuildCache& cache, const std::string& what) {
        const Build& fresh = from.b;
        const Build cached = rebuild(p, &cache);
        ++compared;
        bool ok = fresh.ok == cached.ok && fresh.error == cached.error;
        if (ok && fresh.ok) ok = from.mesh == meshHash(buildMesh(p, cached)) && fresh.planes.size() == cached.planes.size() && fresh.issues.size() == cached.issues.size();
        if (!ok) { ++differ; std::printf("    differs: %s (%s / %s) issues %zu/%zu faces %zu/%zu\n", what.c_str(), fresh.error.c_str(), cached.error.c_str(), fresh.issues.size(), cached.issues.size(), fresh.faces.size(), cached.faces.size()); for (const Issue& i : fresh.issues) std::printf("      F %s\n", i.msg.c_str()); for (const Issue& i : cached.issues) std::printf("      C %s\n", i.msg.c_str()); }
        return cache.reused;
    };
        for (size_t at = (size_t)slice; at < files.size(); at += (size_t)of) {
            Part p;
            if (!loadProject(files[at].string(), p)) continue;
            ++parts;
            const std::string name = files[at].stem().string();
            std::printf("  part %s\n", name.c_str());
            std::fflush(stdout);
            struct Timed { std::chrono::steady_clock::time_point from = std::chrono::steady_clock::now(); ~Timed() { std::printf("    %.1f s\n", std::chrono::duration<double>(std::chrono::steady_clock::now() - from).count()); } } timed;
            RebuildCache cache;
            const Fresh plain = afresh(p); // the part as it is, built from scratch: what every return to it from the cache is held to
            same(p, plain, cache, name + " cold");
            const int all = same(p, afresh(p), cache, name + " warm"); // from scratch once more: it comes out the same each time
            check(p.features.empty() || all > 0 || !plain.b.ok, name + ": an unchanged part comes from the cache");
            int tried = 0;
            for (size_t k = 0; k < p.sketches.size() && tried < 6; ++k) {
                if (p.sketches[k].points.empty()) continue;
                ++tried;
                Part moved = p;
                SkPoint& q = moved.sketches[k].points.back();
                q.x += 0.03 * (std::abs(q.x) + 1); q.y -= 0.02 * (std::abs(q.y) + 1);
                if (same(moved, afresh(moved), cache, name + " " + p.sketches[k].id + " moved") > 0) ++reusedSome;
                same(p, plain, cache, name + " " + p.sketches[k].id + " back");
            }
        }
    std::printf("  %d parts, %d builds compared, %d reused part of the history after a sketch moved\n", parts, compared, reusedSome);
    check(parts > 0, "rebuild cache: parts to test, so run this from the project root");
    check(differ == 0, "rebuild cache: a cached build is the build from scratch");
    check(reusedSome > 0, "rebuild cache: moving a later sketch reuses the features before it");
}

struct Tally { int rejected = 0, built = 0, meshFail = 0, bad = 0, nondet = 0; std::map<std::string, int> kinds; };

static void evaluate(const Part& p, Tally& t, const std::string& category, bool determinism) {
    std::filesystem::create_directories(g_failDir);
    saveProject(p, g_failDir + "/_current.anv"); // if this part crashes the process, it can be replayed with --diag
    Build b = rebuild(p);
    comparePatternBatch(p, b);
    if (!b.ok) { ++t.rejected; return; }
    ++t.built;
    GameMesh m = buildMesh(p, b);
    if (!m.ok) {
        ++t.meshFail;
        std::string msg = "unknown";
        for (const auto& i : m.issues) if (i.sev == Issue::Error) { msg = i.msg; break; }
        size_t c = msg.find(": ");
        t.kinds["mesh" + (c == std::string::npos ? msg : msg.substr(c))]++;
        dumpPart(p, category + "_mesh");
        return;
    }
    MeshCheck ck = checkMesh(p, m);
    if (!ck.closed() || ck.uvOverlaps || ck.islandOverlaps || ck.maxDensityError >= 0.08 || ck.volume <= 0) {
        ++t.bad;
        std::string kind = std::string("check:") + (ck.openEdges ? " open" : "") + (ck.nonManifoldEdges ? " nonmanifold" : "") + (ck.flippedEdges ? " flipped" : "") +
                           (ck.uvOverlaps ? (ck.overlapDepthPx < 0.5 ? " uvOverlap<0.5px" : ck.overlapDepthPx < 4 ? " uvOverlap<4px" : " uvOverlap>=4px") : "") + (ck.islandOverlaps ? " islandOverlap" : "") + (ck.maxDensityError >= 0.08 ? " density" : "") + (ck.volume <= 0 ? " inverted" : "");
        t.kinds[kind]++;
        dumpPart(p, category + "_check");
    }
    if (determinism) {
        Build b2 = rebuild(p);
        GameMesh m2 = buildMesh(p, b2);
        if (!m2.ok || meshHash(m) != meshHash(m2)) ++t.nondet;
    }
}

// Random parts from every shape, boolean and blend, not just the stack.
static void fuzzRich(int iterations, unsigned seed) {
    std::printf("[R] Random parts: %d iterations, seed %u\n", iterations, seed);
    std::mt19937 rng(seed);
    auto rnd = [&](double a, double b) { return std::uniform_real_distribution<double>(a, b)(rng); };
    auto irnd = [&](int a, int b) { return std::uniform_int_distribution<int>(a, b)(rng); };
    auto coord = [&](double range) { return rnd(0, 1) < 0.35 ? (double)irnd(-2, 2) * 0.5 : rnd(-range, range); };
    Tally t;
    int blended = 0;
    auto t0 = std::chrono::steady_clock::now();
    for (int i = 0; i < iterations; ++i) {
        Part p;
        int count = irnd(2, 4);
        for (int k = 0; k < count; ++k) {
            const Shape kind = (Shape)irnd(0, 4);
            Op op = k == 0 ? Op::Base : (Op)irnd(1, 3);
            double a = 1, b = 1, c = 1;
            switch (kind) {
            case Shape::Block: a = rnd(0.5, 2.5); b = rnd(0.5, 2.5); c = rnd(0.5, 2.5); if (rnd(0, 1) < 0.4) a = b = c = 2; break;
            case Shape::Cylinder: a = rnd(0.2, 1.2); b = rnd(0.5, 3); if (rnd(0, 1) < 0.3) a = 0.5; break;
            case Shape::Cone: a = rnd(0.2, 1.2); b = rnd(0, 1) < 0.5 ? 0 : rnd(0.05, 0.15); c = rnd(0.5, 2); break;
            case Shape::Sphere: a = rnd(0.3, 1.2); break;
            default: a = rnd(0.7, 1.4); b = rnd(0.1, 0.5); break;
            }
            const double tilt = kind != Shape::Block && kind != Shape::Sphere && rnd(0, 1) < 0.3 ? (rnd(0, 1) < 0.5 ? 90 : rnd(-60, 60)) : 0;
            const double x = coord(1), y = coord(1), z = coord(1);
            Feature& f = prim(p, "s" + std::to_string(k), kind, op, x, y, z, a, b, c, tilt);
            static const int kSides[] = {6, 8, 12, 16, 24, 32};
            f.sides = kSides[irnd(0, 5)];
            if (rnd(0, 1) < 0.15) f.extraSeamsDeg.push_back(rnd(0, 360));
        }
        evaluate(p, t, "rich", i % 10 == 0);
        // Blend real edges of the result, the way a user clicking edges would.
        if (rnd(0, 1) < 0.6) {
            Build b = rebuild(p);
            if (!b.ok) continue;
            GameMesh m = buildMesh(p, b);
            if (!m.ok) continue;
            std::vector<std::string> keys;
            for (const auto& e : m.edges) if (!e.wallSeam) keys.push_back(e.key);
            if (keys.empty()) continue;
            std::sort(keys.begin(), keys.end());
            keys.erase(std::unique(keys.begin(), keys.end()), keys.end());
            const std::string& key = keys[irnd(0, (int)keys.size() - 1)];
            size_t sep = key.find(" | ");
            Feature bl = blend("b1", rnd(0, 1) < 0.5 ? Kind::Fillet : Kind::Chamfer, rnd(0.02, 0.2), {{key.substr(0, sep), key.substr(sep + 3)}});
            p.features.push_back(bl);
            ++blended;
            evaluate(p, t, "blend", false);
        }
    }
    double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::printf("  built %d (%d with a blend), rejected safely %d, mesh failures %d, failed checks %d, non-deterministic %d\n", t.built, blended, t.rejected, t.meshFail, t.bad, t.nondet);
    std::printf("  %.1f ms per part on average\n", 1000.0 * secs / std::max(iterations, 1));
    std::map<std::string, int> grouped; // numbers in messages would hide how often each failure happens
    for (const auto& [msg, n] : t.kinds) grouped[msg.substr(0, msg.find(" ("))] += n;
    for (const auto& [msg, n] : grouped) std::printf("    %5d x %s\n", n, msg.c_str());
    check(t.meshFail == 0, "no mesh failures in random parts");
    check(t.bad == 0, "no failed checks in random parts");
    check(t.nondet == 0, "random parts rebuild deterministically");
}

// Parts whose solids were sound but whose game mesh wasn't.
static void meshFaultParts() {
    std::puts("[G] Sound solids that meshed badly");
    const std::pair<const char*, const char*> parts[] = {
        {"tiny_edge_beside_blend", "an edge 0.7 microns long at a blend's corner"},
        {"tiny_edges_in_a_row", "edges 0.57 and 1.13 microns long side by side: joining the first brought the second under a micron"},
        {"pocket_between_close_points", "two faces clipping the same corner between points a millimetre apart"},
        {"wall_over_one_step", "a wall turning 86 degrees at 6 sides"},
    };
    for (const auto& [file, what] : parts) {
        Part p;
        std::string err;
        check(loadProject(std::string("tests/parts/") + file + ".anv", p, &err), std::string(file) + " loads: " + err);
        healthy(make(p), what);
    }
}

static int diag(const std::string& path) {
    Part p;
    std::string err;
    if (!loadProject(path, p, &err)) { std::printf("%s\n", err.c_str()); return 2; }
    std::fputs(serializeProject(p).c_str(), stdout);
    Build b = rebuild(p);
    std::printf("build ok=%d %s\n", b.ok, b.error.c_str());
    if (b.ok) { // a kernel result can pass its own check with an edge that strays far from its faces, covered by a huge tolerance
        double worst = 0;
        for (TopExp_Explorer ex(b.shape, TopAbs_EDGE); ex.More(); ex.Next()) worst = std::max(worst, BRep_Tool::Tolerance(TopoDS::Edge(ex.Current())));
        std::printf("largest edge tolerance %.3g\n", worst);
        GProp_GProps g;
        BRepGProp::VolumeProperties(b.shape, g);
        std::printf("solid volume %.4f mm3\n", g.Mass() * 1e9);
    }
    for (const auto& i : b.issues) std::printf("  build issue: %s\n", i.msg.c_str());
    if (!b.ok) return 1;
    GameMesh m = buildMesh(p, b);
    for (const auto& i : m.issues) std::printf("  mesh issue: %s\n", i.msg.c_str());
    if (!m.ok) { for (const auto& f : b.faces) std::printf("  face %s\n", f.id.c_str()); return 1; }
    MeshCheck c = checkMesh(p, m);
    std::printf("open=%d nonmanifold=%d flipped=%d uvOverlap=%d islandOverlap=%d density=%.4f volume=%.5f\n", c.openEdges, c.nonManifoldEdges, c.flippedEdges, c.uvOverlaps, c.islandOverlaps, c.maxDensityError, c.volume);
    const std::vector<TopoStat> topo = topologyQuality(m);
    TopoStat all;
    std::vector<std::array<double, 4>> centre(m.faces.size(), {0, 0, 0, 0}); // each face's vertex average, to aim a render at it
    for (size_t t = 0; t < m.triFace.size(); ++t)
        for (int k = 0; k < 3; ++k) { auto& c = centre[m.triFace[t]]; const Vert& v = m.verts[m.idx[t * 3 + k]]; c[0] += v.p[0]; c[1] += v.p[1]; c[2] += v.p[2]; c[3] += 1; }
    for (size_t i = 0; i < m.faces.size(); ++i) {
        const auto& f = m.faces[i];
        const TopoStat& t = topo[i];
        const double n = std::max(1.0, centre[i][3]);
        std::printf("  %-44s %-9s n=%-3d tris=%-4d quads=%-4d polytris=%-4d stretch=%.3f  irregular=%d fans=%d slivers=%d most=%d score=%d  at %.4f %.4f %.4f\n", f.id.c_str(), f.surface.c_str(), f.sides, f.tris, t.quads, t.tris, f.stretch,
                    t.irregular, t.fans, t.slivers, t.maxAround, t.score(), centre[i][0] / n, centre[i][1] / n, centre[i][2] / n);
        all.quads += t.quads; all.tris += t.tris; all.irregular += t.irregular; all.fans += t.fans; all.slivers += t.slivers; all.maxAround = std::max(all.maxAround, t.maxAround);
    }
    // The part's topology in one line: lower is better, 0 a clean grid everywhere.
    std::printf("topology: quads=%d tris=%d irregular=%d fans=%d slivers=%d most=%d score=%d\n", all.quads, all.tris, all.irregular, all.fans, all.slivers, all.maxAround, all.score());
    for (const EdgeInfo& e : m.edges) std::printf("  edge %-70s points=%zu%s\n", e.key.c_str(), e.poly.size(), e.smooth ? " tangent" : "");
    for (const auto& s : c.openSamples) std::printf("  open: (%.5f %.5f %.5f)-(%.5f %.5f %.5f)\n", s[0], s[1], s[2], s[3], s[4], s[5]);
    for (const auto& s : c.flippedSamples) {
        std::printf("  flipped: (%.5f %.5f %.5f)-(%.5f %.5f %.5f)", s[0], s[1], s[2], s[3], s[4], s[5]);
        auto same = [](const Vert& v, const double* q) { return std::abs(v.p[0] - q[0]) < 2e-6 && std::abs(v.p[1] - q[1]) < 2e-6 && std::abs(v.p[2] - q[2]) < 2e-6; };
        for (size_t t = 0; t < m.idx.size() / 3; ++t) {
            bool hitA = false, hitB = false;
            for (int k = 0; k < 3; ++k) { const Vert& v = m.verts[m.idx[t * 3 + k]]; hitA |= same(v, &s[0]); hitB |= same(v, &s[3]); }
            if (hitA && hitB) std::printf(" [%s]", m.faces[m.triFace[t]].id.c_str());
        }
        std::puts("");
    }
    for (const auto& s : c.nonManifoldSamples) {
        std::printf("  nonmanifold: (%.5f %.5f %.5f)-(%.5f %.5f %.5f)\n", s[0], s[1], s[2], s[3], s[4], s[5]);
        auto near = [](const Vert& v, const double* q) { return std::abs(v.p[0] - q[0]) < 2e-6 && std::abs(v.p[1] - q[1]) < 2e-6 && std::abs(v.p[2] - q[2]) < 2e-6; };
        for (size_t t = 0; t < m.idx.size() / 3; ++t) {
            int hitA = -1, hitB = -1;
            for (int k = 0; k < 3; ++k) { if (near(m.verts[m.idx[t * 3 + k]], &s[0])) hitA = k; if (near(m.verts[m.idx[t * 3 + k]], &s[3])) hitB = k; }
            if (hitA < 0 || hitB < 0) continue;
            int other = 3 - hitA - hitB;
            const Vert& o = m.verts[m.idx[t * 3 + other]];
            const Vert& A = m.verts[m.idx[t * 3 + hitA]]; const Vert& B = m.verts[m.idx[t * 3 + hitB]];
            std::printf("    tri %zu on %s dir %d third (%.5f %.5f %.5f) flat A(%.4f %.4f) B(%.4f %.4f)\n", t, m.faces[m.triFace[t]].id.c_str(), (hitB - hitA + 3) % 3, o.p[0], o.p[1], o.p[2], A.flat[0], A.flat[1], B.flat[0], B.flat[1]);
        }
    }
    if (!c.overlapSample.empty()) std::printf("  overlap: %s\n", c.overlapSample.c_str());
    return 0;
}

static void fuzz(int iterations, unsigned seed) {
    std::printf("[9] Random edits: %d iterations, seed %u\n", iterations, seed);
    std::mt19937 rng(seed);
    auto rnd = [&](double a, double b) { return std::uniform_real_distribution<double>(a, b)(rng); };
    auto pick = [&](std::initializer_list<double> l) { return *(l.begin() + std::uniform_int_distribution<int>(0, (int)l.size() - 1)(rng)); };
    int rejected = 0, built = 0, meshFail = 0, bad = 0, nondet = 0, sidesWrong = 0, unnamed = 0;
    std::map<std::string, int> firstErrors;
    // The stack's shapes, edited at random through its options, and their side counts and drawn seams.
    StackOptions o;
    int wallSides = 24, coneSides = 24;
    bool wallExplicit = false, coneExplicit = false;
    std::vector<double> wallSeams, coneSeams;
    auto t0 = std::chrono::steady_clock::now();
    for (int i = 0; i < iterations; ++i) {
        switch (std::uniform_int_distribution<int>(0, 8)(rng)) {
        case 0: { double r = rnd(0.1, 1.2); if (rnd(0, 1) < 0.3) r = pick({0.5, 1.0}); o.cylR = r; o.coneR1 = r; break; }
        case 1: { double x = rnd(-1.3, 1.3); if (rnd(0, 1) < 0.3) x = pick({0.0, 0.4, 1.0, -1.0}); o.cylX = x; o.coneX = x; break; }
        case 2: { double y = rnd(-1.3, 1.3); if (rnd(0, 1) < 0.3) y = pick({0.0, 0.4, 1.0, -1.0}); o.cylY = y; o.coneY = y; break; }
        case 3: { double z = pick({2.0, 2.0, 1.5, 0.5, -0.5}); double h = rnd(0.5, 3.5); o.cylZ = z; o.cylH = h; o.coneZ = z + h; break; }
        case 4: { wallSides = (int)pick({6, 8, 12, 16, 24, 32, 48}); wallExplicit = rnd(0, 1) < 0.5; break; }
        case 5: { coneSides = (int)pick({6, 8, 12, 16, 24, 32, 48}); coneExplicit = rnd(0, 1) < 0.5; break; }
        case 6: wallSeams = rnd(0, 1) < 0.5 ? std::vector<double>{} : std::vector<double>{pick({90.0, 180.0, 37.5, rnd(0, 360)})}; break;
        case 7: coneSeams = rnd(0, 1) < 0.5 ? std::vector<double>{} : std::vector<double>{pick({90.0, 180.0, 37.5, rnd(0, 360)})}; break;
        case 8: { double s = pick({1.0, 2.0, 2.0, 3.0, rnd(1, 4)}); o.cubeX = s; o.cubeY = pick({s, rnd(1, 4)}); o.cubeZ = pick({2.0, 2.0, rnd(1, 3)}); break; }
        }
        Part attempt = stack(o);
        auto* w = feat(attempt, "cylinder1"); auto* c = feat(attempt, "cone1");
        w->sides = wallSides; w->sidesExplicit = wallExplicit; w->extraSeamsDeg = wallSeams;
        c->sides = coneSides; c->sidesExplicit = coneExplicit; c->extraSeamsDeg = coneSeams;
        const std::string wallName = face(attempt, "cylinder1", "wall"), coneName = face(attempt, "cone1", "wall");
        Build b = rebuild(attempt);
        if (!b.ok) { ++rejected; firstErrors["rejected: " + b.error]++; continue; } // rule: the last good result stays
        ++built;
        GameMesh m = buildMesh(attempt, b);
        if (!m.ok) {
            ++meshFail;
            dumpPart(attempt, "stack_mesh");
            std::string msg = m.issues.empty() ? "unknown" : m.issues.back().msg;
            firstErrors["mesh: " + msg.substr(msg.find(':') == std::string::npos ? 0 : msg.find(':'))]++;
            continue;
        }
        MeshCheck ck = checkMesh(attempt, m);
        bool ok = ck.closed() && ck.uvOverlaps == 0 && ck.islandOverlaps == 0 && ck.maxDensityError < 0.08 && ck.volume > 0;
        if (!ok) {
            ++bad;
            dumpPart(attempt, "stack_check");
            char buf[160];
            std::snprintf(buf, sizeof(buf), "check: open=%d nonmanifold=%d flipped=%d uvOverlap=%d", ck.openEdges > 0, ck.nonManifoldEdges > 0, ck.flippedEdges > 0, ck.uvOverlaps > 0);
            firstErrors[std::string(buf) + (ck.maxDensityError >= 0.08 ? " density" : "") + (ck.volume <= 0 ? " inverted" : "")]++;
        }
        for (const auto& f : m.faces) if (f.root.find("/new") != std::string::npos) ++unnamed;
        // On a shared circle one setting wins, so a wall may carry either shape's value, but never a third.
        for (const auto& f : m.faces)
            if ((f.root == wallName || f.root == coneName) && f.sides != w->sides && f.sides != c->sides) ++sidesWrong;
        if (i % 10 == 0) { Build b2 = rebuild(attempt); GameMesh m2 = buildMesh(attempt, b2); if (meshHash(m) != meshHash(m2)) ++nondet; }
    }
    double secs = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::printf("  built %d, rejected safely %d, mesh failures %d, failed checks %d\n", built, rejected, meshFail, bad);
    std::printf("  wrong side counts %d, unnamed faces %d, non-deterministic rebuilds %d\n", sidesWrong, unnamed, nondet);
    std::printf("  %.1f ms per edit on average\n", 1000.0 * secs / std::max(iterations, 1));
    for (const auto& [msg, n] : firstErrors) std::printf("    %5d x %s\n", n, msg.c_str());
    check(meshFail == 0, "no mesh failures in random edits");
    check(bad == 0, "no failed checks in random edits");
    check(nondet == 0, "rebuilds are deterministic");
    check(sidesWrong == 0, "side counts are honored");
    check(unnamed == 0, "every face keeps a name");
}

static Feature blend(const std::string& id, Kind k, double size, std::vector<EdgeRef> edges) {
    Feature f; f.id = id; f.kind = k; f.radius = size; f.edges = std::move(edges); return f;
}

// One FBX per case, for checking UVs by eye in Blender.
static void samples(const std::string& dir) {
    std::puts("[S] Sample parts");
    std::vector<std::pair<std::string, Part>> list;
    auto block = [](Part& p) { prim(p, "cube1", Shape::Block, Op::Base, 0, 0, 0, 2, 2, 2); };
    list.push_back({"01_stack_union", stack()});
    { StackOptions o; o.cylX = o.coneX = 0.5; list.push_back({"02_union_off_center", stack(o)}); }
    { StackOptions o; o.cylX = o.coneX = 1.0; list.push_back({"03_union_over_edge", stack(o)}); }
    { Part p; block(p); prim(p, "hole1", Shape::Cylinder, Op::Cut, 0, 0, -1, 0.5, 4); list.push_back({"04_subtract_hole", p}); }
    { Part p; block(p); prim(p, "hole1", Shape::Cylinder, Op::Cut, 0, 0.6, -1, 0.4, 5, 1, 25); list.push_back({"05_subtract_angled_hole", p}); }
    { Part p; block(p); prim(p, "cylinder1", Shape::Cylinder, Op::Intersect, 0, 0, -1, 1.2, 4); list.push_back({"06_intersect_cube_cylinder", p}); }
    { Part p; prim(p, "cylinder1", Shape::Cylinder, Op::Base, 0, 0, 0, 0.6, 3); prim(p, "cross1", Shape::Cylinder, Op::Union, 0, 2, 1.5, 0.35, 4, 1, 90); list.push_back({"07_two_cylinders_tee", p}); }
    { Part p; block(p); prim(p, "sphere1", Shape::Sphere, Op::Union, 0, 0, 2, 0.8); list.push_back({"08_sphere_union_cube", p}); }
    { Part p; block(p); prim(p, "sphere1", Shape::Sphere, Op::Cut, 0, 0, 2, 0.8); list.push_back({"09_sphere_subtract_cube", p}); }
    { Part p; prim(p, "cylinder1", Shape::Cylinder, Op::Base, 0, 0, 0, 0.7, 2); prim(p, "torus1", Shape::Torus, Op::Union, 0, 0, 1, 1.1, 0.25); list.push_back({"10_torus_union_cylinder", p}); }
    for (Kind k : {Kind::Chamfer, Kind::Fillet}) {
        Part p; block(p);
        const std::string top = face(p, "cube1", "top"), front = face(p, "cube1", "front"), right = face(p, "cube1", "right");
        p.features.push_back(blend(k == Kind::Chamfer ? "chamfer1" : "fillet1", k, 0.25, {{top, front}, {top, right}, {front, right}}));
        list.push_back({k == Kind::Chamfer ? "11_chamfer_cube_edges" : "12_fillet_cube_edges", p});
    }
    { Part p = stack(); p.features.push_back(blend("chamfer1", Kind::Chamfer, 0.1, {{face(p, "cylinder1", "wall"), face(p, "cube1", "top")}})); list.push_back({"13_chamfer_circular_joint", p}); }
    { Part p = stack(); p.features.push_back(blend("fillet1", Kind::Fillet, 0.12, {{face(p, "cylinder1", "wall"), face(p, "cube1", "top")}})); list.push_back({"14_fillet_circular_joint", p}); }
    { StackOptions o; o.coneR1 = 0.3; list.push_back({"16_ring_cone_on_cylinder", stack(o)}); }
    {
        // Parts made from sketches, driven by variables.
        Part p;
        p.variables = {{"w", "3"}, {"d", "w/4"}};
        Sketch s = rectSketch(3, 2);
        s.constraints[5].expr = "w";
        s.points.push_back({5, 1.5, 1});
        SkEntity k; k.id = 15; k.type = SkType::Circle; k.p0 = 5; k.r = 0.5; s.entities.push_back(k);
        p.sketches = {s};
        Feature e; e.id = "extrude1"; e.kind = Kind::Extrude; e.op = Op::Base; e.sketch = "sketch1"; e.c = 0.5; e.exprs["depth"] = "d";
        p.features = {e};
        list.push_back({"17_sketch_plate_with_hole", p});
        Part r;
        Sketch rs = rectSketch(1, 2);
        for (SkPoint& q : rs.points) q.x += 1;
        rs.constraints[4].value = 1;
        rs.points.push_back({5, 0, 0}); rs.points.push_back({6, 0, 1});
        SkEntity ax; ax.id = 15; ax.p0 = 5; ax.p1 = 6; ax.construction = true; rs.entities.push_back(ax);
        r.sketches = {rs};
        Feature rv; rv.id = "revolve1"; rv.kind = Kind::Revolve; rv.op = Op::Base; rv.sketch = "sketch1"; rv.axis = 15; rv.a = 360; rv.sides = 32;
        r.features = {rv};
        list.push_back({"18_sketch_revolved_ring", r});
        Sketch tube = rectSketch(1, 2);
        Sketch tubePath;
        tubePath.id = "sketch2";
        tubePath.plane = 1;
        skAddLine(tubePath, skAddPoint(tubePath, 0.5, 0), skAddPoint(tubePath, 0.5, 3));
        Part swept;
        swept.sketches = {tube, tubePath};
        Feature sw; sw.id = "sweep1"; sw.kind = Kind::Sweep; sw.op = Op::Base; sw.sketch = "sketch1"; sw.path = "sketch2";
        swept.features = {sw};
        list.push_back({"19_sweep", swept});
        Sketch upper = rectSketch(1, 2);
        upper.id = "sketch2";
        upper.offset = 2;
        Part lofted;
        lofted.sketches = {tube, upper};
        Feature lf; lf.id = "loft1"; lf.kind = Kind::Loft; lf.op = Op::Base; lf.sections = {"sketch1", "sketch2"};
        lofted.features = {lf};
        list.push_back({"20_loft", lofted});
        Part plate;
        prim(plate, "cube1", Shape::Block, Op::Base, 0, 0, 0, 10, 2, 1);
        prim(plate, "cylinder1", Shape::Cylinder, Op::Cut, -3, 0, -1, 0.5, 3);
        Feature row; row.id = "linear1"; row.kind = Kind::LinearPattern; row.op = Op::Union; row.a = 3; row.b = 3; row.axis = 0; row.patternTargets = {"cylinder1"};
        plate.features.push_back(row);
        list.push_back({"21_linear_pattern_of_holes", plate});
        Part ring;
        prim(ring, "cube1", Shape::Block, Op::Base, 3, 0, 0, 1, 1, 1);
        Feature around; around.id = "circular1"; around.kind = Kind::CircularPattern; around.op = Op::Union; around.a = 6; around.b = 360; around.axis = 2;
        ring.features.push_back(around);
        list.push_back({"22_circular_pattern", ring});
        Part mirrored;
        prim(mirrored, "cube1", Shape::Block, Op::Base, 2, 0, 0, 1, 1, 1);
        Feature mir; mir.id = "mirror1"; mir.kind = Kind::Mirror; mir.op = Op::Union;
        PlaneRef yz; yz.type = PlaneRef::Plane; yz.key = "2";
        mir.planeRefs = {yz};
        mirrored.features.push_back(mir);
        list.push_back({"23_mirror", mirrored});
        // A part in mm, as the app makes them: its FBX should come out 120 mm tall, in meters.
        Part inMm;
        inMm.scale = 0.001;
        prim(inMm, "cube1", Shape::Block, Op::Base, 0, 0, 0, 100, 100, 80);
        Feature& mmCyl = prim(inMm, "cylinder1", Shape::Cylinder, Op::Union, 0, 0, 80, 30, 40); mmCyl.sides = 24; mmCyl.sidesExplicit = true;
        Feature mmFillet; mmFillet.id = "fillet1"; mmFillet.kind = Kind::Fillet; mmFillet.op = Op::Union; mmFillet.radius = 5; mmFillet.edges = {{face(inMm, "cylinder1", "wall"), face(inMm, "cylinder1", "top")}};
        inMm.features.push_back(mmFillet);
        list.push_back({"24_part_in_mm", inMm});
    }
    {
        Part p; block(p); prim(p, "hole1", Shape::Cylinder, Op::Cut, 0, 0, -1, 0.5, 4);
        const std::string hole = face(p, "hole1", "wall");
        p.features.push_back(blend("fillet1", Kind::Fillet, 0.1, {{hole, face(p, "cube1", "top")}}));
        p.features.push_back(blend("chamfer1", Kind::Chamfer, 0.1, {{hole, face(p, "cube1", "bottom")}}));
        list.push_back({"15_hole_fillet_and_chamfer", p});
    }
    for (auto& [name, p] : list) {
        saveProject(p, dir + "/" + name + ".anv"); // so each opens in Argon, or in --diag and --topo
        Out o = make(p);
        healthy(o, name);
        if (!o.b.ok || !o.m.ok) continue;
        std::string err;
        check(writeFbx(o.m, dir + "/" + name + ".fbx", &err), name + " FBX: " + err);
        double worst = 0; for (const auto& f : o.m.faces) if (!f.developable) worst = std::max(worst, f.stretch);
        std::printf("  %-30s %5zu tris %3zu islands atlas %5d  density error %.1f%%  curved surfaces %.0f%%\n", name.c_str(), o.m.idx.size() / 3, o.m.islands.size(), o.m.atlas, o.c.maxDensityError * 100, worst * 100);
    }
}

// Sketch mirror and patterns: copies land where they should, follow their sources and values, keep their ids when the
// count changes, survive saving, and extrude into separate solids.
static void patternTests() {
    std::puts("[M] Sketch mirror and patterns");
    auto near = [](const SkPoint* p, double x, double y) { return p && std::abs(p->x - x) < 1e-6 && std::abs(p->y - y) < 1e-6; };
    { // Move/Copy/Rotate/Scale/Stretch Entities (skTransform). An L: a from (0,0) to (2,0), b from (2,0) up to (2,2).
        auto lShape = [](Sketch& s, int& a, int& b, int& corner) {
            s.id = "sketch1";
            const int p0 = skAddPoint(s, 0, 0); corner = skAddPoint(s, 2, 0); const int p2 = skAddPoint(s, 2, 2);
            a = skAddLine(s, p0, corner); b = skAddLine(s, corner, p2);
        };
        int a, b, corner;
        Sketch s; lShape(s, a, b, corner);
        SkTransform t; t.dy = 5;
        SkTransformResult r = skTransform(s, {a}, t, false, true, false, false);
        const SkEntity* la = findEntity(s, a); const SkEntity* lb = findEntity(s, b);
        check(la && lb && near(findPoint(s, la->p1), 2, 5) && near(findPoint(s, lb->p0), 2, 0) && la->p1 != lb->p0, "transform: without relations a moved line comes off the one it shared a corner with");
        check(solveSketch(s).ok, "transform: the split sketch solves");

        Sketch k; lShape(k, a, b, corner);
        skTransform(k, {a}, t, true, true, false, false);
        lb = findEntity(k, b);
        check(lb && near(findPoint(k, lb->p0), 2, 5) && near(findPoint(k, lb->p1), 2, 2), "transform: keeping relations, the shared corner moves and the joined line stretches");

        Sketch h; lShape(h, a, b, corner);
        const int hz = skAddConstraint(h, ConType::Horizontal, a);
        const int len = skAddConstraint(h, ConType::Distance, findEntity(h, a)->p0, corner, 2);
        SkTransform turn; turn.angle = 90;
        skTransform(h, {a, b}, turn, true, true, false, false);
        const SkConstraint* hc = nullptr; for (const SkConstraint& c : h.constraints) if (c.id == hz) hc = &c;
        check(hc && hc->type == ConType::Vertical, "transform: a quarter turn makes Horizontal Vertical");
        check(near(findPoint(h, corner), 0, 2) && solveSketch(h).ok, "transform: rotated 90 degrees about the origin, and it still solves");
        SkTransform grow; grow.sx = grow.sy = 2;
        skTransform(h, {a, b}, grow, true, true, false, false);
        const SkConstraint* lc = nullptr; for (const SkConstraint& c : h.constraints) if (c.id == len) lc = &c;
        check(lc && std::abs(lc->value - 4) < 1e-9 && solveSketch(h).ok && near(findPoint(h, corner), 0, 4), "transform: scaling by 2 doubles a dimension among the scaled curves");
        SkTransform odd; odd.angle = 30;
        skTransform(h, {a, b}, odd, true, true, false, false);
        bool hv = false; for (const SkConstraint& c : h.constraints) hv = hv || c.type == ConType::Horizontal || c.type == ConType::Vertical;
        check(!hv && solveSketch(h).ok, "transform: a 30 degree turn drops Horizontal and Vertical");

        Sketch c; lShape(c, a, b, corner);
        skAddConstraint(c, ConType::Fix, corner, 0, 2, 0);
        r = skTransform(c, {a, b}, t, false, true, false, false);
        check(r.removedRelations == 1 && solveSketch(c).ok && near(findPoint(c, corner), 2, 5), "transform: without relations a Fix stops holding it");
        Sketch c2; lShape(c2, a, b, corner);
        skAddConstraint(c2, ConType::Fix, corner, 0, 2, 0);
        skTransform(c2, {a, b}, t, true, true, false, false);
        solveSketch(c2);
        check(near(findPoint(c2, corner), 2, 0), "transform: keeping relations, a Fix holds the corner back");

        Sketch cp; lShape(cp, a, b, corner);
        r = skTransform(cp, {a, b}, t, true, true, true, false);
        check(cp.entities.size() == 4 && r.items.size() == 2 && near(findPoint(cp, corner), 2, 0), "transform: a copy leaves its sources");
        const SkEntity* copied = r.items.empty() ? nullptr : findEntity(cp, r.items[0]);
        check(copied && near(findPoint(cp, copied->p1), 2, 5), "transform: the copy is moved");

        Sketch st; lShape(st, a, b, corner);
        SkTransform right; right.dx = 1;
        skTransform(st, {corner}, right, false, true, false, true);
        la = findEntity(st, a); lb = findEntity(st, b);
        check(la && lb && la->p1 == lb->p0 && near(findPoint(st, corner), 3, 0) && near(findPoint(st, la->p0), 0, 0) && near(findPoint(st, lb->p1), 2, 2),
              "transform: stretching a corner moves it alone and both lines follow");
    }
    auto fixLine = [](Sketch& s, double x0, double y0, double x1, double y1) {
        const int a = skAddPoint(s, x0, y0), b = skAddPoint(s, x1, y1);
        skAddConstraint(s, ConType::Fix, a, 0, x0, y0);
        skAddConstraint(s, ConType::Fix, b, 0, x1, y1);
        const int l = skAddLine(s, a, b);
        for (SkEntity& e : s.entities) if (e.id == l) e.construction = true;
        return l;
    };
    { // Mirror: a rectangle across a vertical line follows its width; an arc turns the other way; a point on the axis is shared.
        Sketch s = rectSketch(2, 1);
        const int axis = fixLine(s, 4, -1, 4, 3);
        std::string why;
        std::vector<int> made = skMirror(s, {11, 12, 13, 14}, axis, &why);
        check(made.size() == 4, "mirror: four lines copied: " + why);
        SolveResult r = solveSketch(s);
        check(r.ok && r.dof == 0, "mirror: the copy is fully defined by its source, dof " + std::to_string(r.dof));
        const SkEntity* first = made.empty() ? nullptr : findEntity(s, made[0]);
        check(first && near(findPoint(s, first->p0), 8, 0) && near(findPoint(s, first->p1), 6, 0), "mirror: the bottom line's ends are mirrored");
        s.constraints[5].value = 3; // wider
        r = solveSketch(s);
        check(r.ok && first && near(findPoint(s, first->p1), 5, 0), "mirror: the copy follows the source's width");
        check(skMirror(s, {11}, 11, &why).empty(), "mirror: the axis alone has nothing to mirror");
        check(skMirror(s, {11}, 0, &why).empty() && !why.empty(), "mirror: needs a line");

        Sketch t; t.id = "sketch1";
        const int ax = fixLine(t, 0, -5, 0, 5);
        const int c = skAddPoint(t, -3, 0), p1 = skAddPoint(t, -1, 0), p2 = skAddPoint(t, -3, 2);
        const int arc = skAddArc(t, c, p1, p2); // counter-clockwise from (-1, 0) to (-3, 2)
        const int on = skAddPoint(t, 0, 1), off = skAddPoint(t, -2, 3);
        const int touching = skAddLine(t, on, off);
        made = skMirror(t, {arc, touching}, ax, &why);
        check(made.size() == 2, "mirror: an arc and a line copied: " + why);
        const SkEntity* m = made.size() == 2 ? findEntity(t, made[0]) : nullptr;
        check(m && m->type == SkType::Arc && near(findPoint(t, m->p0), 3, 0) && near(findPoint(t, m->p1), 3, 2) && near(findPoint(t, m->p2), 1, 0),
              "mirror: the arc's copy runs counter-clockwise from the mirrored end to the mirrored start");
        const SkEntity* ml = made.size() == 2 ? findEntity(t, made[1]) : nullptr;
        check(ml && ml->p0 == on && near(findPoint(t, ml->p1), 2, 3), "mirror: a point on the axis is shared");
        bool kept = false;
        for (const SkConstraint& k : t.constraints) if (k.type == ConType::PointOnEntity && k.a == on && k.b == ax) kept = true;
        check(kept && solveSketch(t).ok, "mirror: the shared point is kept on the axis");
    }
    { // Linear pattern: three rectangles in a row, following the source's width, ids kept as the count changes.
        Sketch s = rectSketch(2, 1);
        std::string why;
        const int id = skAddPattern(s, {11, 12, 13, 14}, false, 0, 3, 5, &why);
        check(id && s.patterns.size() == 1 && s.patterns[0].curves.size() == 8 && s.patterns[0].points.size() == 8, "linear pattern: two copies of four lines: " + why);
        if (!id) return;
        SolveResult r = solveSketch(s);
        check(r.ok && r.dof == 0, "linear pattern: copies add no freedom, dof " + std::to_string(r.dof));
        const std::vector<int> kept = s.patterns[0].curves;
        const SkEntity* last = findEntity(s, kept.back()); // the second copy's left side, from (0, 1) to (0, 0)
        check(last && near(findPoint(s, last->p0), 10, 1) && near(findPoint(s, last->p1), 10, 0), "linear pattern: the second copy is 10 along");
        s.constraints[5].value = 3;
        r = solveSketch(s);
        const SkEntity* bottom = findEntity(s, kept[4]);
        check(r.ok && bottom && near(findPoint(s, bottom->p1), 13, 0), "linear pattern: copies follow the source's width");
        s.patterns[0].count = 5;
        skApplyGroups(s);
        check(s.patterns[0].curves.size() == 16 && std::equal(kept.begin(), kept.end(), s.patterns[0].curves.begin()), "linear pattern: a higher count keeps the copies' ids");
        s.patterns[0].count = 2;
        skApplyGroups(s);
        check(s.patterns[0].curves.size() == 4 && s.entities.size() == 8, "linear pattern: a lower count removes copies");
        s.patterns[0].flip = true;
        skApplyGroups(s);
        check(near(findPoint(s, findEntity(s, s.patterns[0].curves[0])->p0), -5, 0), "linear pattern: reversed goes the other way");
        s.patterns[0].flip = false;
        // Along a line at 90 degrees.
        const int up = fixLine(s, -2, 0, -2, 10);
        s.patterns[0].dir = up;
        skApplyGroups(s);
        check(near(findPoint(s, findEntity(s, s.patterns[0].curves[0])->p0), 0, 5), "linear pattern: along a line");
        // A count from a variable, and saving, extruding.
        Part p; p.variables = {{"n", "4"}}; p.sketches = {s};
        p.sketches[0].patterns[0].countExpr = "n";
        Feature e; e.id = "extrude1"; e.kind = Kind::Extrude; e.op = Op::Base; e.sketch = "sketch1"; e.c = 1;
        p.features = {e};
        Out o = make(p);
        healthy(o, "linear pattern: extruded");
        check(std::abs(o.c.volume - 4 * 3) < 1e-6, "linear pattern: four 3 x 1 blocks from a variable count: " + std::to_string(o.c.volume));
        Part back; std::string whyLoad;
        check(parseProject(serializeProject(p), back, &whyLoad) && back.sketches[0].patterns.size() == 1, "linear pattern: survives saving: " + whyLoad);
        if (!back.sketches[0].patterns.empty()) {
            const SkPattern& b = back.sketches[0].patterns[0];
            check(b.countExpr == "n" && b.dir == up && b.curves == p.sketches[0].patterns[0].curves && std::abs(b.spacing - 5) < 1e-12, "linear pattern: its settings and ids come back");
        }
        Out again = make(back);
        check(std::abs(again.c.volume - o.c.volume) < 1e-9, "linear pattern: the loaded part builds the same");
        // Deleting a copy makes plain curves; deleting the pattern takes its copies.
        Sketch plain = s;
        skDeleteEntity(plain, plain.patterns[0].curves[0]);
        check(plain.patterns.empty() && plain.entities.size() == 4 + 1 + 3, "linear pattern: deleting a copy leaves plain curves");
        Sketch gone = s;
        skDeletePattern(gone, gone.patterns[0].id);
        check(gone.patterns.empty() && gone.entities.size() == 5, "linear pattern: deleting it takes its copies");
        // Copy and paste carries it along.
        std::vector<int> all;
        for (const SkEntity& k : s.entities) all.push_back(k.id);
        Sketch to; to.id = "to";
        skPaste(to, skCopy(s, all), 0, 20);
        check(to.patterns.size() == 1 && to.patterns[0].dir != 0 && to.patterns[0].curves.size() == 4, "linear pattern: copied and pasted whole");
    }
    { // Along an arc: each copy exactly on it, evenly. And along a path, which is chosen curves only.
        Sketch s; s.id = "sketch1";
        const int c = skAddPoint(s, 0, 0), a = skAddPoint(s, 10, 0), b = skAddPoint(s, -10, 0);
        const int arc = skAddArc(s, c, a, b);
        const int dot = skAddCircle(s, skAddPoint(s, 10, 0), 1);
        SkPattern p; p.kind = kSkCurve; p.dir = arc; p.count = 5;
        std::string why;
        check(skAddPatternOf(s, {dot}, p, &why) && s.patterns[0].curves.size() == 4, "curve pattern along an arc: " + why);
        const double half = std::acos(-1.0);
        for (int k = 0; k < 4 && k < (int)s.patterns[0].curves.size(); ++k) {
            const SkPoint* q = findPoint(s, findEntity(s, s.patterns[0].curves[k])->p0);
            const double at = half * (k + 1) / 4;
            check(std::hypot(q->x - 10 * std::cos(at), q->y - 10 * std::sin(at)) < 1e-9, "curve pattern: copy " + std::to_string(k + 1) + " on the arc");
        }
        const int line = skAddLine(s, b, skAddPoint(s, -10, -20));
        skAddLine(s, skAddPoint(s, -10, -20), skAddPoint(s, 30, -20));
        const int apart = skAddLine(s, skAddPoint(s, 50, 0), skAddPoint(s, 60, 0));
        SkConstraint path; path.id = s.nextId++; path.type = ConType::PathLength; path.path = {arc, line}; path.a = arc; path.driven = true;
        s.constraints.push_back(path);
        s.patterns[0].dir = path.id; s.patterns[0].count = 3;
        SolveResult r = solveSketch(s);
        bool whole = false;
        const double length = 10 * half + 20;
        check(r.ok && std::abs(skFollowedLength(s, path.id, &whole) - length) < 1e-9 && whole && std::abs(skFollowedLength(s, arc) - length - 40) < 1e-9,
              "path: only its own curves count, a curve alone takes all those joined to it");
        { const SkPoint* q = findPoint(s, findEntity(s, s.patterns[0].curves[0])->p0); const double at = length / 2 / 10;
          check(std::hypot(q->x - 10 * std::cos(at), q->y - 10 * std::sin(at)) < 1e-9, "path: the middle copy at half its length"); }
        for (SkConstraint& k : s.constraints) if (k.id == path.id) k.path.push_back(apart);
        skFollowedLength(s, path.id, &whole);
        check(!whole, "path: a curve apart makes it not continuous");
        { std::vector<int> along = skFollowedCurves(s, arc, {dot}); std::sort(along.begin(), along.end());
          check(along.size() == 3 && std::find(along.begin(), along.end(), apart) == along.end(), "path: made from a curve, it takes those joined to it"); }
        { Part pp; pp.sketches = {s}; for (SkConstraint& k : pp.sketches[0].constraints) k.hidden = true; Part back; std::string err;
          check(parseProject(serializeProject(pp), back, &err) && back.sketches[0].constraints.back().hidden, "path: a hidden length stays hidden"); }
        skDeleteEntity(s, apart);
        check(skPathOf(s, path.id) && skPathOf(s, path.id)->path.size() == 2, "path: losing a curve keeps the rest");
        Sketch pasted; pasted.id = "sketch2";
        skPaste(pasted, skCopy(s, {line, arc}), 0, 0);
        bool there = false;
        for (const SkConstraint& k : pasted.constraints) there = there || (k.type == ConType::PathLength && k.path.size() == 2 && findEntity(pasted, k.path[1]));
        check(there, "path: copied and pasted with its curves");
        skDeleteConstraint(s, path.id);
        check(s.patterns[0].dir == arc, "path: deleted, its pattern follows its first curve");
        // Filling a circle: an area with no straight side.
        Sketch f; f.id = "sketch1";
        const int hole = skAddCircle(f, skAddPoint(f, 0, 0), 1), rim = skAddCircle(f, skAddPoint(f, 0, 0), 10);
        p = SkPattern{}; p.kind = kSkFill; p.targets = {rim}; p.spacing = 4; p.stagger = 90;
        check(skAddPatternOf(f, {hole}, p, &why) && f.patterns[0].curves.size() == 20, "fill pattern in a circle: 21 spots 4 apart within 10, got " + std::to_string(f.patterns.empty() ? 0 : f.patterns[0].curves.size()) + " " + why);
    }
    { // A pattern in two directions, its copies kept through changed counts and skips, and a freed spacing.
        auto circleSketch = [&](int& center, int& circle) {
            Sketch s; s.id = "sketch1";
            center = skAddPoint(s, 0, 0);
            skAddConstraint(s, ConType::Fix, center, 0, 0, 0);
            circle = skAddCircle(s, center, 1);
            skAddConstraint(s, ConType::Radius, circle, 0, 1);
            return s;
        };
        int c, circle;
        Sketch s = circleSketch(c, circle);
        SkPattern p; p.count = 3; p.spacing = 5; p.two = true; p.count2 = 2; p.spacing2 = 4; p.angle2 = 90;
        std::string why;
        check(skAddPatternOf(s, {circle}, p, &why) && s.patterns[0].curves.size() == 5, "grid pattern: 3 by 2 makes five copies: " + why);
        auto at = [&](int curve) { const SkPoint* q = findPoint(s, findEntity(s, curve)->p0); return std::make_pair(q->x, q->y); };
        auto spot = [&](double x, double y) { for (int id : s.patterns[0].curves) if (std::hypot(at(id).first - x, at(id).second - y) < 1e-9) return id; return 0; };
        const int far = spot(10, 4), up = spot(0, 4);
        check(far && up, "grid pattern: copies along both");
        s.patterns[0].count = 5; s.patterns[0].count2 = 3;
        solveSketch(s);
        check(s.patterns[0].curves.size() == 14 && spot(10, 4) == far && spot(0, 4) == up, "grid pattern: changed counts keep each copy's id");
        s.patterns[0].skip = {1 + 1000};
        solveSketch(s);
        check(s.patterns[0].curves.size() == 13 && !spot(5, 4) && spot(10, 4) == far, "grid pattern: a skipped copy is left out, the rest keep their ids");
        Part part; part.sketches = {s};
        part.sketches[0].patterns[0].off = 2; part.sketches[0].patterns[0].labels[1] = {0.5, -2};
        Part back;
        check(parseProject(serializeProject(part), back, &why) && back.sketches[0].patterns.size() == 1, "grid pattern: survives saving: " + why);
        const SkPattern& b = back.sketches[0].patterns[0];
        check(b.two && b.count2 == 3 && b.spacing2 == 4 && b.angle2 == 90 && b.skip == s.patterns[0].skip && b.off == 2 && b.labels.count(1) && b.labels.at(1).second == -2 && b.curves == s.patterns[0].curves,
              "grid pattern: its settings come back");

        // The spacing's dimension deleted: the copies stay, can slide, and a relation on one places them all.
        s = circleSketch(c, circle);
        p = SkPattern{}; p.count = 4; p.spacing = 5;
        skAddPatternOf(s, {circle}, p, &why);
        SolveResult r = solveSketch(s);
        check(r.ok && r.dof == 0, "freed spacing: nothing is free before");
        s.patterns[0].off = 1 << 1;
        r = solveSketch(s);
        check(r.ok && r.dof == 1 && std::abs(s.patterns[0].spacing - 5) < 1e-12, "freed spacing: the copies stay, free to slide: dof " + std::to_string(r.dof));
        const int third = findEntity(s, s.patterns[0].curves[2])->p0;
        const int mark = skAddPoint(s, 18, 0);
        skAddConstraint(s, ConType::Fix, mark, 0, 18, 0);
        skAddConstraint(s, ConType::Coincident, third, mark);
        r = solveSketch(s);
        check(r.ok && r.dof == 0 && std::abs(s.patterns[0].spacing - 6) < 1e-6, "freed spacing: Coincident on the third copy sets it to 6: " + std::to_string(s.patterns[0].spacing));
        s.constraints.back().b = skAddPoint(s, -9, 0);
        skAddConstraint(s, ConType::Fix, s.constraints.back().b, 0, -9, 0);
        r = solveSketch(s);
        check(r.ok && std::abs(s.patterns[0].spacing - 3) < 1e-6 && s.patterns[0].flip, "freed spacing: past zero it turns round and stays positive");
        // Dragged by a copy.
        s = circleSketch(c, circle);
        skAddPatternOf(s, {circle}, p, &why);
        s.patterns[0].off = 1 << 1;
        solveSketch(s);
        SkDrag drag; drag.point = findEntity(s, s.patterns[0].curves[0])->p0; drag.x = 7; drag.y = 1;
        r = solveSketch(s, &drag);
        check(r.ok && std::abs(s.patterns[0].spacing - 7) < 1e-3, "freed spacing: dragging a copy slides them: " + std::to_string(s.patterns[0].spacing));
        // A dimension between two copies, and a tangent to a copy's curve.
        s = circleSketch(c, circle);
        skAddPatternOf(s, {circle}, p, &why);
        s.patterns[0].off = 1 << 1;
        solveSketch(s);
        skAddConstraint(s, ConType::Distance, findEntity(s, s.patterns[0].curves[0])->p0, findEntity(s, s.patterns[0].curves[2])->p0, 9);
        r = solveSketch(s);
        check(r.ok && std::abs(s.patterns[0].spacing - 4.5) < 1e-6, "freed spacing: a dimension between copies sets it");
        // Around a point: the angle freed.
        s = circleSketch(c, circle);
        const int around = skAddPoint(s, 10, 0);
        skAddConstraint(s, ConType::Fix, around, 0, 10, 0);
        p = SkPattern{}; p.kind = kSkCircular; p.dir = around; p.count = 3; p.angle = 30; p.equal = false;
        skAddPatternOf(s, {circle}, p, &why);
        s.patterns[0].off = 1 << 2;
        solveSketch(s);
        const int target = skAddPoint(s, 10, -10);
        skAddConstraint(s, ConType::Fix, target, 0, 10, -10);
        skAddConstraint(s, ConType::Coincident, findEntity(s, s.patterns[0].curves[1])->p0, target);
        r = solveSketch(s);
        check(r.ok && std::abs(s.patterns[0].angle - 45) < 1e-6, "freed angle: a copy on a point sets it to 45: " + std::to_string(s.patterns[0].angle));
        // Along a held spacing, a relation on a copy moves its source.
        s = Sketch{}; s.id = "sketch1";
        c = skAddPoint(s, 0.2, 0.1);
        circle = skAddCircle(s, c, 1);
        p = SkPattern{}; p.spacing = 5;
        skAddPatternOf(s, {circle}, p, &why);
        solveSketch(s);
        skAddConstraint(s, ConType::Fix, findEntity(s, s.patterns[0].curves[0])->p0, 0, 6, 2);
        r = solveSketch(s);
        check(r.ok && near(findPoint(s, c), 1, 2), "a relation on a copy of a held pattern moves its source");
        // Copies placed by points: a relation on one moves what it goes by.
        s = Sketch{}; s.id = "sketch1";
        c = skAddPoint(s, 0, 0);
        circle = skAddCircle(s, c, 1);
        const int goal = skAddPoint(s, 8, 0);
        skAddConstraint(s, ConType::Fix, goal, 0, 8, 0);
        p = SkPattern{}; p.kind = kSkPoints; p.targets = {goal};
        skAddPatternOf(s, {circle}, p, &why);
        solveSketch(s);
        const Sketch kept = s;
        skAddConstraint(s, ConType::Fix, findEntity(s, s.patterns[0].curves[0])->p0, 0, 9, 9);
        r = solveSketch(s);
        check(!r.ok && near(findPoint(s, c), findPoint(kept, c)->x, findPoint(kept, c)->y), "a relation no pattern can meet is reported, and moves nothing");
    }
    { // Circular pattern: a circle six times around the origin.
        Sketch s; s.id = "sketch1";
        const int o = skAddPoint(s, 0, 0);
        skAddConstraint(s, ConType::Fix, o, 0, 0, 0);
        const int c = skAddPoint(s, 5, 0);
        skAddConstraint(s, ConType::Fix, c, 0, 5, 0);
        const int circle = skAddCircle(s, c, 1);
        skAddConstraint(s, ConType::Radius, circle, 0, 1);
        std::string why;
        const int id = skAddPattern(s, {circle}, true, o, 6, 360, &why);
        check(id && s.patterns.size() == 1 && s.patterns[0].curves.size() == 5, "circular pattern: five copies: " + why);
        if (!id) return;
        check(solveSketch(s).ok, "circular pattern: solves");
        const SkEntity* second = findEntity(s, s.patterns[0].curves[2]); // 180 degrees round
        check(second && near(findPoint(s, second->p0), -5, 0) && std::abs(second->r - 1) < 1e-9, "circular pattern: the third copy is opposite");
        for (SkConstraint& k : s.constraints) if (k.type == ConType::Radius) k.value = 2;
        solveSketch(s);
        check(std::abs(findEntity(s, s.patterns[0].curves[0])->r - 2) < 1e-9, "circular pattern: copies follow the radius");
        s.patterns[0].angle = 90; // spread over a quarter turn: 18 degrees apart
        skApplyGroups(s);
        const SkPoint* end = findPoint(s, findEntity(s, s.patterns[0].curves.back())->p0);
        check(near(end, 0, 5), "circular pattern: equal spacing over 90 degrees ends at 90");
        s.patterns[0].angle = 360; // apart again, so the solids don't overlap
        skApplyGroups(s);
        Part p; p.sketches = {s};
        Feature e; e.id = "extrude1"; e.kind = Kind::Extrude; e.op = Op::Base; e.sketch = "sketch1"; e.c = 1;
        p.features = {e};
        Out out = make(p);
        const int failed = g_fail;
        healthy(out, "circular pattern: extruded");
        if (g_fail != failed) dumpPart(p, "pattern");
        // The volume is the mesh's: a cylinder meshed with 24 sides holds 1.1% less than a round one.
        check(std::abs(out.c.volume - 6 * 3.14159265358979 * 4) < 0.02 * 6 * 3.14159265358979 * 4, "circular pattern: six cylinders: " + std::to_string(out.c.volume));
    }
    // The other kinds: a circle of radius 0.5, copied by each; its copies' centers tell where they went.
    auto circleAt = [](Sketch& s, double x, double y) { s.id = "sketch1"; const int c = skAddPoint(s, x, y); return skAddCircle(s, c, 0.5); };
    auto centers = [](const Sketch& s, const SkPattern& p) {
        std::vector<std::pair<double, double>> out;
        for (int id : p.curves) if (const SkEntity* e = findEntity(s, id)) if (const SkPoint* c = findPoint(s, e->p0)) out.push_back({c->x, c->y});
        return out;
    };
    auto at = [](const std::vector<std::pair<double, double>>& list, size_t k, double x, double y) { return k < list.size() && std::abs(list[k].first - x) < 1e-6 && std::abs(list[k].second - y) < 1e-6; };
    { // Curve driven: along a line from the circle, three spread over its length; then at a spacing that fits only two.
        Sketch s;
        const int circle = circleAt(s, 0, 0);
        const int path = fixLine(s, 0, 0, 10, 0);
        SkPattern set; set.kind = kSkCurve; set.dir = path; set.count = 3; set.equal = true;
        std::string why;
        const int id = skAddPatternOf(s, {circle}, set, &why);
        check(id && s.patterns.size() == 1, "curve pattern: made: " + why);
        if (!id) return;
        auto c = centers(s, s.patterns[0]);
        check(c.size() == 2 && at(c, 0, 5, 0) && at(c, 1, 10, 0), "curve pattern: copies spread along the whole line");
        s.patterns[0].equal = false; s.patterns[0].spacing = 6;
        skApplyGroups(s);
        c = centers(s, s.patterns[0]);
        check(c.size() == 1 && at(c, 0, 6, 0) && !s.patterns[0].problem.empty(), "curve pattern: copies that don't fit are left out, and it says so: " + s.patterns[0].problem);
    }
    { // Point driven: a copy on each picked point; the source goes by its center.
        Sketch s;
        const int circle = circleAt(s, 1, 1);
        const int a = skAddPoint(s, 4, 1), b = skAddPoint(s, -2, 3);
        SkPattern set; set.kind = kSkPoints; set.targets = {a, b};
        std::string why;
        const int id = skAddPatternOf(s, {circle}, set, &why);
        const auto c = id ? centers(s, s.patterns[0]) : std::vector<std::pair<double, double>>{};
        check(id && at(c, 0, 4, 1) && at(c, 1, -2, 3), "point pattern: a copy on each point: " + why);
        for (SkPoint& q : s.points) if (q.id == a) q.x = 6;
        skApplyGroups(s);
        check(id && at(centers(s, s.patterns[0]), 0, 6, 1), "point pattern: copies follow their points");
    }
    { // Fill: a 10 x 10 square filled 2 apart in a square grid, then kept 1.5 from its sides, then staggered.
        Sketch s = rectSketch(10, 10);
        const int c = skAddPoint(s, 5, 5), circle = skAddCircle(s, c, 0.5);
        SkPattern set; set.kind = kSkFill; set.targets = {11, 12, 13, 14}; set.spacing = 2; set.stagger = 90;
        std::string why;
        const int id = skAddPatternOf(s, {circle}, set, &why);
        check(id && s.patterns.size() == 1 && s.patterns[0].curves.size() == 24, "fill pattern: a 5 x 5 grid, the source one of them: " + why + ", got " + std::to_string(s.patterns.empty() ? 0 : s.patterns[0].curves.size()));
        if (!id) return;
        s.patterns[0].margin = 1.5;
        skApplyGroups(s);
        check(s.patterns[0].curves.size() == 8, "fill pattern: a margin keeps copies off the boundary, got " + std::to_string(s.patterns[0].curves.size()));
        s.patterns[0].margin = 0; s.patterns[0].stagger = 60;
        skApplyGroups(s);
        bool inside = true;
        for (const auto& [x, y] : centers(s, s.patterns[0])) inside = inside && x > 0 && x < 10 && y > 0 && y < 10;
        check(inside && s.patterns[0].curves.size() > 20, "fill pattern: staggered rows, all inside");
        s.patterns[0].stagger = 90;
        skApplyGroups(s);
        Part p; p.sketches = {s};
        Feature e; e.id = "extrude1"; e.kind = Kind::Extrude; e.op = Op::Base; e.sketch = "sketch1"; e.c = 1;
        p.features = {e};
        Out out = make(p);
        const int failed = g_fail;
        healthy(out, "fill pattern: extruded");
        if (g_fail != failed) dumpPart(p, "pattern");
        const double want = 100 - 25 * 3.14159265358979 * 0.25;
        check(std::abs(out.c.volume - want) < 0.02 * want, "fill pattern: a plate with 25 holes: " + std::to_string(out.c.volume));
    }
    { // Table: a row per copy, each a move and a turn about the sources' middle.
        Sketch s;
        const int circle = circleAt(s, 1, 0);
        SkPattern set; set.kind = kSkTable;
        set.rows = {{TableCell{2}, TableCell{0}, TableCell{0}}, {TableCell{0}, TableCell{3}, TableCell{90}}};
        std::string why;
        const int id = skAddPatternOf(s, {circle}, set, &why);
        const auto c = id ? centers(s, s.patterns[0]) : std::vector<std::pair<double, double>>{};
        check(id && c.size() == 2 && at(c, 0, 3, 0) && at(c, 1, 1, 3), "table pattern: a copy per row: " + why);
    }
    { // Variable: each copy is the sketch solved with its row's dimensions; here the circle's distance and radius.
        Sketch s; s.id = "sketch1";
        const int o = skAddPoint(s, 0, 0);
        skAddConstraint(s, ConType::Fix, o, 0, 0, 0);
        const int c = skAddPoint(s, 2, 0);
        const int dx = skAddConstraint(s, ConType::HDistance, o, c, 2);
        skAddConstraint(s, ConType::VDistance, o, c, 0);
        const int circle = skAddCircle(s, c, 0.5);
        const int radius = skAddConstraint(s, ConType::Radius, circle, 0, 0.5);
        SkPattern set; set.kind = kSkVariable; set.columns = {dx, radius};
        set.rows = {{TableCell{5}, TableCell{1}}, {TableCell{9}, TableCell{1.5}}};
        std::string why;
        const int id = skAddPatternOf(s, {circle}, set, &why);
        check(id != 0, "variable pattern: made: " + why);
        if (!id) return;
        check(solveSketch(s).ok, "variable pattern: the sketch still solves");
        const auto cs = centers(s, s.patterns[0]);
        const SkEntity* second = findEntity(s, s.patterns[0].curves.back());
        check(at(cs, 0, 5, 0) && at(cs, 1, 9, 0) && second && std::abs(second->r - 1.5) < 1e-6, "variable pattern: each copy has its row's distance and radius");
        check(std::abs(findEntity(s, circle)->r - 0.5) < 1e-9 && std::abs(findPoint(s, c)->x - 2) < 1e-9, "variable pattern: the source keeps its own values");
        // A row's cell from an expression with the row number.
        Part p; p.sketches = {s};
        p.sketches[0].patterns[0].rows[1][0].expr = "i*4";
        std::string err;
        resolveParameters(p, &err);
        check(std::abs(p.sketches[0].patterns[0].rows[1][0].value - 8) < 1e-9, "variable pattern: i is the row number in a cell: " + err);
        // Every kind survives saving.
        SkPattern table; table.kind = kSkTable; table.rows = {{TableCell{1, "w"}, TableCell{2}, TableCell{0}}};
        Sketch& k = p.sketches[0];
        const int extra = circleAt(k, -5, 0);
        skAddPatternOf(k, {extra}, table, &why);
        p.variables = {{"w", "1.5"}};
        const std::string text = serializeProject(p);
        Part back;
        check(parseProject(text, back, &err) && serializeProject(back) == text, "variable and table patterns survive saving: " + err);
        if (back.sketches.size() == 1 && back.sketches[0].patterns.size() == 2) {
            const SkPattern& v = back.sketches[0].patterns[0];
            const SkPattern& t = back.sketches[0].patterns[1];
            check(v.kind == kSkVariable && v.columns == std::vector<int>{dx, radius} && v.rows.size() == 2 && v.rows[1][0].expr == "i*4", "variable pattern: its columns and rows come back");
            check(t.kind == kSkTable && t.rows.size() == 1 && t.rows[0][0].expr == "w", "table pattern: a cell's expression comes back");
        } else check(false, "both patterns come back");
    }
}

// Feature patterns past linear and circular, Insert Part and Move/Copy Body. Each pattern of holes is checked against
// the same three holes made by a linear pattern: a 10 x 2 x 1 plate with holes at x = -3, 0 and 3.
static void viewCameraTests() {
    std::puts("[C] Cameras");
    auto same3 = [](const double* a, const double* b) { return std::abs(a[0] - b[0]) + std::abs(a[1] - b[1]) + std::abs(a[2] - b[2]) < 1e-9; };
    const double X[3] = {1, 0, 0}, Y[3] = {0, 1, 0}, Z[3] = {0, 0, 1}, front[3] = {0, -1, 0}, deg = 180 / 3.14159265358979323846;
    double r[3], u[3], b[3];
    {
        ViewCamera c;
        c.aim = false;
        cameraAxes(c, r, u, b);
        check(same3(r, X) && same3(u, Y) && same3(b, Z), "camera: at 0, 0, 0 it looks straight down, as Blender's");
        c.rot[0] = 90;
        cameraAxes(c, r, u, b);
        check(same3(r, X) && same3(u, Z) && same3(b, front), "camera: at 90, 0, 0 it looks along +Y with Z up");
        ViewCamera aimed;
        aimed.pos[1] = -7;
        cameraAxes(aimed, r, u, b);
        check(same3(r, X) && same3(u, Z) && same3(b, front), "camera: in front of the origin and aimed at it, Z is up");
    }
    int wrong = 0;
    for (double x = -180; x <= 180; x += 45) for (double y = -90; y <= 90; y += 45) for (double z = -180; z <= 180; z += 45) {
        ViewCamera turned;
        turned.aim = false;
        turned.rot[0] = x; turned.rot[1] = y; turned.rot[2] = z;
        cameraAxes(turned, r, u, b);
        ViewCamera loose = turned, aimed;
        cameraAngles(r, u, b, loose.rot, aimed.roll);
        for (int k = 0; k < 3; ++k) { aimed.pos[k] = 3 + k; aimed.target[k] = aimed.pos[k] - 5 * b[k]; }
        for (const ViewCamera* c : {&loose, &aimed}) {
            double r2[3], u2[3], b2[3];
            cameraAxes(*c, r2, u2, b2);
            if (!same3(r, r2) || !same3(u, u2) || !same3(b, b2)) ++wrong;
        }
    }
    check(wrong == 0, "camera: its angles, and its aim and roll, give the same view back, straight up and down too: " + std::to_string(wrong) + " wrong");
    ViewCamera lens;
    const double across = std::atan(cameraTanHalf(lens) * 1920 / 1080) * 2 * deg;
    check(std::abs(across - 39.5978) < 1e-3, "camera: 50 mm sees 39.6 degrees across, as Blender's, got " + std::to_string(across));
    std::swap(lens.width, lens.height);
    check(std::abs(std::atan(cameraTanHalf(lens)) * 2 * deg - 39.5978) < 1e-3, "camera: in portrait the 36 mm are along the height");

    Part part;
    part.variables.push_back({"away", "120"});
    for (int i = 0; i < 2; ++i) {
        ViewCamera cam;
        cam.name = i ? "Close up" : "Camera";
        cam.pos[0] = -12.25; cam.pos[2] = 1.0 / 3; cam.target[1] = 4; cam.roll = 5; cam.rot[2] = -30; cam.lens = 85; cam.orthoScale = 33;
        cam.aim = !i; cam.ortho = i; cam.width = 800 + i; cam.height = 600;
        if (i) cam.exprs["y"] = "away * 2";
        part.cameras.push_back(cam);
    }
    part.activeCamera = 1;
    std::string why;
    check(renameVariable(part, "away", "reach", &why) && part.cameras[1].exprs["y"] == "reach * 2", "camera: renaming a variable renames it in a camera: " + why);
    Part back;
    const std::string text = serializeProject(part);
    const bool read = parseProject(text, back, &why);
    check(read && back.cameras.size() == 2 && back.activeCamera == 1 && serializeProject(back) == text, "camera: saved and loaded the same: " + why);
    if (read && back.cameras.size() == 2) {
        const ViewCamera& k = back.cameras[1];
        check(k.name == "Close up" && !k.aim && k.ortho && k.width == 801 && k.height == 600 && k.pos[2] == 1.0 / 3 && k.lens == 85 && k.exprs.count("y") == 1, "camera: every value comes back");
    }
}
// Features left out of the game mesh (Feature::bakeOnly): what the mesh is built from, and where its texels land.
struct LeftOut { Out whole, game; std::vector<BakeTexel> texels; std::vector<DetailTexel> landed; };
// sides: the whole part's surface is cut that finely round, for a game mesh coarser than it, as the app's CAD view is.
static LeftOut leaveOut(const Part& p, const std::string& name, int size = 512, int sides = 0) {
    LeftOut r;
    r.whole = make(p);
    if (!r.whole.b.ok || !r.whole.m.ok) { check(false, name + ": the whole part failed: " + r.whole.b.error); return r; }
    check(partLeavesOut(p), name + ": something is left out");
    r.game.b = rebuild(gameMeshPart(r.whole.b));
    if (r.game.b.ok) { r.game.m = buildMesh(p, r.game.b); if (r.game.m.ok) r.game.c = checkMesh(p, r.game.m); }
    healthy(r.game, name + ", the game mesh");
    if (!r.game.m.ok) return r;
    Part fine = p;
    if (sides) for (Feature& f : fine.features) { f.sides = sides; f.sidesExplicit = true; }
    Build cut = r.whole.b;
    if (sides) for (Feature& f : cut.resolved.features) { f.sides = sides; f.sidesExplicit = true; } // the mesher reads them there
    const GameMesh surface = sides ? buildMesh(fine, cut) : r.whole.m;
    check(surface.ok, name + ": the surface meshes");
    std::vector<CadTri> cad(surface.idx.size() / 3);
    for (size_t t = 0; t < cad.size(); ++t) {
        const std::string& id = surface.faces[surface.triFace[t]].id;
        for (size_t f = 0; f < r.whole.b.faces.size(); ++f) if (r.whole.b.faces[f].id == id) cad[t].face = (int)f;
        for (int k = 0; k < 3; ++k) for (int c = 0; c < 3; ++c) {
            cad[t].p[k][c] = (float)surface.verts[surface.idx[t * 3 + k]].p[c];
            cad[t].n[k][c] = (float)surface.verts[surface.idx[t * 3 + k]].n[c];
        }
    }
    r.texels = bakeTexels(r.game.m, size, [](int) { return 0; });
    r.landed = DetailBake(r.whole.b, cad, r.game.m).land(r.texels, size, [](int) { return 1; });
    return r;
}
// The world normal the game mesh's map gives a texel over a plain material.
static std::array<double, 3> mapNormal(const LeftOut& r, size_t i) {
    const float flat[3] = {0, 0, 1};
    float o[3];
    normalOnGameMesh(r.texels[i], r.landed[i], flat, o);
    const BakeTexel& t = r.texels[i];
    const double b[3] = {(t.n[1] * t.t[2] - t.n[2] * t.t[1]) * t.sign, (t.n[2] * t.t[0] - t.n[0] * t.t[2]) * t.sign, (t.n[0] * t.t[1] - t.n[1] * t.t[0]) * t.sign};
    std::array<double, 3> w;
    for (int k = 0; k < 3; ++k) w[k] = o[0] * t.t[k] + o[1] * b[k] + o[2] * t.n[k];
    return w;
}
static bool madeBy(const Out& o, const std::string& feature) { for (const FaceStat& f : o.m.faces) if (f.root.substr(0, f.root.find('/')) == feature) return true; return false; }
static void leftOutTests() {
    std::puts("[O] Features left out of the game mesh");
    auto plate = [](double t = 0.2) { Part p; prim(p, "plate", Shape::Block, Op::Base, 0, 0, 0, 2, 2, t); return p; };
    {
        Part p = plate();
        prim(p, "boss", Shape::Block, Op::Union, 0, 0, 0.2, 0.5, 0.5, 0.1);
        feat(p, "boss")->bakeOnly = true;
        Feature f = blend("fillet1", Kind::Fillet, 0.02, {{face(p, "boss", "top"), face(p, "boss", "front")}});
        p.features.push_back(f);
        Part back;
        std::string err;
        check(parseProject(serializeProject(p), back, &err) && feat(back, "boss")->bakeOnly && !feat(back, "plate")->bakeOnly && serializeProject(back) == serializeProject(p), "left out: the flag survives saving " + err);
        LeftOut r = leaveOut(p, "left-out boss");
        check(madeBy(r.whole, "boss") && !madeBy(r.game, "boss") && !madeBy(r.game, "fillet1"), "left-out boss: the game mesh lacks it and its fillet, the whole part has both");
        check(r.game.m.idx.size() == 36, "left-out boss: the game mesh is the plain plate, " + std::to_string(r.game.m.idx.size() / 3) + " triangles");
        check(std::abs(r.whole.c.volume - 0.825) < 1e-3 && std::abs(r.game.c.volume - 0.8) < 1e-6, "left-out boss: volumes " + std::to_string(r.whole.c.volume) + " and " + std::to_string(r.game.c.volume));
        int on = 0, off = 0, wrongOn = 0, wrongOff = 0, ring = 0, wrongRing = 0;
        for (size_t i = 0; i < r.landed.size(); ++i) {
            const BakeTexel& t = r.texels[i];
            const DetailTexel& l = r.landed[i];
            const bool top = t.n[2] > 0.9;
            if (top && std::abs(t.p[0]) < 0.24 && t.p[1] > -0.2 && t.p[1] < 0.24) { ++on; if (!l.detail || l.at.material != 1 || std::abs(l.at.p[2] - 0.3) > 1e-5 || l.at.n[2] < 0.999) ++wrongOn; }
            else if (!top || std::abs(t.p[0]) > 0.26 || std::abs(t.p[1]) > 0.26) { ++off; if (l.detail || l.hole || std::abs(l.at.p[2] - t.p[2]) > 1e-5) ++wrongOff; }
            if (top && std::abs(t.p[1]) < 0.2 && (l.bend[0] || l.bend[1])) {
                ++ring;
                const std::array<double, 3> w = mapNormal(r, i);
                if (w[0] * (t.p[0] > 0 ? 1 : -1) < 0.3 || std::abs(w[1]) > 0.05 || std::abs(std::abs(t.p[0]) - 0.25) > 0.04) ++wrongRing; // within two texels of 1/64
            }
        }
        check(on > 500 && !wrongOn, "left-out boss: texels over it land on its top, " + std::to_string(wrongOn) + " wrong of " + std::to_string(on));
        check(off > 5000 && !wrongOff, "left-out boss: texels beside it stay, " + std::to_string(wrongOff) + " wrong of " + std::to_string(off));
        check(ring > 100 && !wrongRing, "left-out boss: its straight sides show as a ring bent outward, " + std::to_string(wrongRing) + " wrong of " + std::to_string(ring));
        feat(p, "boss")->bakeOnly = false;
        check(!partLeavesOut(p), "nothing is left out once it's put back");
    }
    {
        // Ticking "leave out" with a warm cache, as the app does: the steps taken from it hold the tick as it was when they
        // were built, and the user's tire kept its ribs in the game mesh.
        Part p;
        std::string err;
        check(loadProject("tests/parts/left_out_tire.anv", p, &err), "left-out tire: loads " + err);
        RebuildCache whole, game;
        auto ribs = [&](bool leave, const std::string& what) {
            if (Feature* f = feat(p, "revolve3")) f->bakeOnly = leave;
            const Build w = rebuild(p, &whole);
            const Build b = rebuild(gameMeshPart(w), &game);
            bool in = false, inWhole = false;
            for (const FaceRec& r : b.faces) in = in || r.root.rfind("revolve3/", 0) == 0;
            for (const FaceRec& r : w.faces) inWhole = inWhole || r.root.rfind("revolve3/", 0) == 0;
            check(w.ok && b.ok && inWhole && in == !leave, "left-out tire: " + what + (in ? ", the ribs are in the game mesh" : ", the ribs aren't in the game mesh"));
        };
        ribs(false, "kept");
        ribs(true, "ticked");
        ribs(true, "built again");
        ribs(false, "unticked");
        ribs(true, "ticked again");
    }
    {
        // A coarse round wall with its edge's fillet left out, as on the user's tire: its facets are 3.4 mm inside the true
        // wall, and texels landed from them took the fillet's wrong side, dashes along the edge.
        Part p;
        prim(p, "drum", Shape::Cylinder, Op::Base, 0, 0, 0, 0.4, 0.2);
        feat(p, "drum")->sides = 24;
        feat(p, "drum")->sidesExplicit = true;
        Feature f = blend("fillet1", Kind::Fillet, 0.02, {{face(p, "drum", "wall"), face(p, "drum", "top")}});
        f.bakeOnly = true;
        p.features.push_back(f);
        LeftOut r = leaveOut(p, "left-out fillet on a coarse drum", 1024, 360);
        int wall = 0, wrongWall = 0, top = 0, wrongTop = 0;
        double worst = 0;
        for (size_t i = 0; i < r.landed.size(); ++i) {
            const BakeTexel& t = r.texels[i];
            const float* n = r.landed[i].at.n;
            const double deep = 0.2 - t.p[2];
            if (std::abs(t.n[2]) < 0.1) { // the fillet's nearest point, seen from that deep on the true wall
                const double up = deep < 0.02 ? (0.02 - deep) / std::hypot(0.02, 0.02 - deep) : 0, off = std::abs(n[2] - up);
                ++wall; if (off > 0.03) ++wrongWall;
                worst = std::max(worst, off);
            } else if (t.n[2] > 0.9) { ++top; if (n[2] < 0.69) ++wrongTop; }
        }
        check(wall > 1000 && !wrongWall, "left-out fillet on a coarse drum: the wall takes its half of the round, " + std::to_string(wrongWall) + " of " + std::to_string(wall) + " texels wrong, up to " + std::to_string(worst));
        check(top > 1000 && !wrongTop, "left-out fillet on a coarse drum: the top takes its half, " + std::to_string(wrongTop) + " of " + std::to_string(top) + " wrong");
    }
    {
        // Tangents run smoothly over the user's tire: one per triangle left a step at every diagonal and row, creases in Blender.
        Part p;
        std::string err;
        check(loadProject("tests/parts/left_out_tire.anv", p, &err), "tire tangents: loads " + err);
        Out o;
        o.b = rebuild(gameMeshPart(rebuild(p)));
        o.m = buildMesh(p, o.b);
        const int size = 2048;
        const std::vector<BakeTexel> texels = bakeTexels(o.m, size, [](int) { return 0; });
        std::vector<int> at(size_t(size) * size, -1);
        for (size_t i = 0; i < texels.size(); ++i) at[texels[i].pixel] = (int)i;
        double most = 0;
        int pairs = 0;
        for (const BakeTexel& a : texels)
            for (int step : {1, size}) {
                if (a.pixel + step >= size * size || at[a.pixel + step] < 0 ) continue;
                const BakeTexel& b = texels[at[a.pixel + step]];
                if (b.face != a.face || b.tri == a.tri || o.m.triIsland[a.tri] != o.m.triIsland[b.tri] || std::hypot(a.p[0] - b.p[0], a.p[1] - b.p[1], a.p[2] - b.p[2]) > 0.01) continue;
                ++pairs;
                most = std::max(most, (double)std::hypot(a.t[0] - b.t[0], a.t[1] - b.t[1], a.t[2] - b.t[2]));
            }
        check(pairs > 100 && most < 0.03, "tire tangents: no step between its triangles, up to " + std::to_string(most) + " over " + std::to_string(pairs) + " pairs");
        // A line round the crowned tread stays one: texels of a ring land on it, where they slid a texel along the axis
        // in the middle of every facet, and the left-out ribs' edges came out as dashes.
        const LeftOut r = leaveOut(p, "left-out tire", 1024, 360);
        std::map<long long, std::vector<float>> rings; // by where they are along the axis, to 0.01 mm: where they land along it
        for (size_t i = 0; i < r.landed.size(); ++i)
            if (r.game.m.faces[r.texels[i].face].root == "revolve2/side/e4") rings[std::llround(r.texels[i].p[0] * 1e5)].push_back(r.landed[i].at.p[0]);
        int onTread = 0, slid = 0;
        for (auto& [at, landed] : rings) {
            std::sort(landed.begin(), landed.end());
            for (float x : landed) { ++onTread; slid += std::abs(x - landed[landed.size() / 2]) > 2e-4; }
        }
        check(onTread > 10000 && slid * 200 < onTread, "left-out tire: each ring of the tread lands on one ring, " + std::to_string(slid) + " of " + std::to_string(onTread) + " texels off it");
    }
    {
        // A blind hole and one right through.
        Part p = plate();
        prim(p, "blind", Shape::Cylinder, Op::Cut, -0.5, 0, 0.1, 0.2, 0.5);
        prim(p, "through", Shape::Cylinder, Op::Cut, 0.5, 0, -0.1, 0.2, 0.5);
        feat(p, "blind")->bakeOnly = feat(p, "through")->bakeOnly = true;
        LeftOut r = leaveOut(p, "left-out holes");
        int in = 0, wrong = 0, open = 0, wrongOpen = 0, ring = 0, wrongRing = 0, stray = 0;
        for (size_t i = 0; i < r.landed.size(); ++i) {
            const BakeTexel& t = r.texels[i];
            const DetailTexel& l = r.landed[i];
            const double db = std::hypot(t.p[0] + 0.5, t.p[1]), dt = std::hypot(t.p[0] - 0.5, t.p[1]);
            const bool flat = std::abs(t.n[2]) > 0.9;
            if (t.n[2] > 0.9 && db < 0.19) { ++in; if (!l.detail || std::abs(l.at.p[2] - 0.1) > 1e-5 || l.at.n[2] < 0.999) ++wrong; }
            if (flat && dt < 0.19) { ++open; if (!l.hole) ++wrongOpen; }
            if (flat && db > 0.21 && dt > 0.21 && (l.hole || l.detail)) ++stray;
            if (t.n[2] > 0.9 && db < 0.3 && (l.bend[0] || l.bend[1])) { // toward the hole's middle
                ++ring;
                const std::array<double, 3> w = mapNormal(r, i);
                if (-(w[0] * (t.p[0] + 0.5) + w[1] * t.p[1]) / db < 0.7 * std::hypot(w[0], w[1])) ++wrongRing;
            }
        }
        check(in > 200 && !wrong, "left-out blind hole: texels over it land on its bottom, " + std::to_string(wrong) + " wrong of " + std::to_string(in));
        check(open > 400 && !wrongOpen && !stray, "left-out through hole: closed and flat, " + std::to_string(wrongOpen) + " wrong of " + std::to_string(open) + ", " + std::to_string(stray) + " stray");
        check(ring > 50 && !wrongRing, "left-out blind hole: its rim bends into it, " + std::to_string(wrongRing) + " wrong of " + std::to_string(ring));
    }
    {
        // A round on an edge the game mesh keeps sharp: 45 degrees at the edge from both sides, flat where it ends.
        Part p;
        prim(p, "cube1", Shape::Block, Op::Base, 0, 0, 0, 2, 2, 2);
        p.features.push_back(blend("fillet1", Kind::Fillet, 0.1, {{face(p, "cube1", "top"), face(p, "cube1", "right")}}));
        p.features.back().bakeOnly = true;
        LeftOut r = leaveOut(p, "left-out fillet", 1024);
        int near = 0, wrongNear = 0, far = 0, wrongFar = 0;
        for (size_t i = 0; i < r.landed.size(); ++i) {
            const BakeTexel& t = r.texels[i];
            const bool top = t.n[2] > 0.9, right = t.n[0] > 0.9;
            if (!top && !right) continue;
            const double d = top ? 1 - t.p[0] : 2 - t.p[2];
            const std::array<double, 3> w = mapNormal(r, i);
            const double facing = top ? w[2] : w[0], other = top ? w[0] : w[2];
            if (d < 0.005) { ++near; if (std::abs(facing - 0.72) > 0.06 || other < 0.6) ++wrongNear; }
            if (d > 0.11) { ++far; if (facing < 0.9999) ++wrongFar; }
        }
        check(near > 100 && !wrongNear, "left-out fillet: 45 degrees at the sharp edge, " + std::to_string(wrongNear) + " wrong of " + std::to_string(near));
        check(far > 10000 && !wrongFar, "left-out fillet: flat past it, " + std::to_string(wrongFar) + " wrong of " + std::to_string(far));
    }
    {
        // A bolt as a body of its own standing on the plate, its copies, and one that hangs on a wall above the plate.
        Part p = plate();
        prim(p, "wall", Shape::Block, Op::Union, -0.9, 0, 0.2, 0.2, 2, 1);
        prim(p, "bolt", Shape::Cylinder, Op::NewBody, -0.2, 0, 0.2, 0.1, 0.1);
        Feature row; row.id = "linear1"; row.kind = Kind::LinearPattern; row.op = Op::NewBody; row.a = 3; row.b = 0.4; row.axis = 0; row.patternBodies = {face(p, "bolt", "top")};
        p.features.push_back(row);
        prim(p, "hung", Shape::Block, Op::Union, -0.7, 0.6, 0.6, 0.2, 0.3, 0.2);
        feat(p, "bolt")->bakeOnly = feat(p, "hung")->bakeOnly = true;
        LeftOut r = leaveOut(p, "left-out bolts");
        check(!madeBy(r.game, "bolt") && !madeBy(r.game, "linear1") && !madeBy(r.game, "hung") && madeBy(r.game, "wall"), "left-out bolts: a pattern of a left-out body goes with it");
        int on = 0, wrong = 0, under = 0, painted = 0, side = 0, wrongSide = 0;
        for (size_t i = 0; i < r.landed.size(); ++i) {
            const BakeTexel& t = r.texels[i];
            const DetailTexel& l = r.landed[i];
            if (t.n[2] > 0.9 && t.p[2] < 0.3) {
                for (double x : {-0.2, 0.2, 0.6}) if (std::hypot(t.p[0] - x, t.p[1]) < 0.09) { ++on; if (!l.detail || std::abs(l.at.p[2] - 0.3) > 1e-5) ++wrong; }
                if (t.p[0] < -0.61 && std::abs(t.p[1] - 0.6) < 0.14) { ++under; if (l.detail) ++painted; }
            }
            if (t.n[0] > 0.9 && t.p[0] < -0.7 && std::abs(t.p[1] - 0.6) < 0.14 && std::abs(t.p[2] - 0.7) < 0.09) { ++side; if (!l.detail || std::abs(l.at.p[0] + 0.6) > 1e-5) ++wrongSide; }
        }
        check(on > 100 && !wrong, "left-out bolts: each copy is baked at its height, " + std::to_string(wrong) + " wrong of " + std::to_string(on));
        check(side > 100 && !wrongSide, "left-out bolts: the one on the wall is baked on the wall, " + std::to_string(wrongSide) + " wrong of " + std::to_string(side));
        check(under > 100 && !painted, "left-out bolts: and not on the plate under it, " + std::to_string(painted) + " of " + std::to_string(under));
    }
    {
        // A pattern of a left-out and a kept feature keeps the kept one's copies, in their place (a mirrored pattern's
        // middle is of both).
        Part p = plate();
        prim(p, "peg", Shape::Cylinder, Op::Union, -0.6, -0.5, 0.2, 0.1, 0.2);
        prim(p, "dot", Shape::Cylinder, Op::Union, -0.6, 0.5, 0.2, 0.1, 0.1);
        Feature row; row.id = "linear1"; row.kind = Kind::LinearPattern; row.op = Op::Union; row.a = 3; row.b = 0.5; row.axis = 0; row.patternTargets = {"peg", "dot"};
        p.features.push_back(row);
        feat(p, "dot")->bakeOnly = true;
        LeftOut r = leaveOut(p, "left-out half of a pattern");
        const double peg = 3.14159265 * 0.01 * 0.2;
        check(std::abs(r.game.c.volume - 0.8 - 3 * peg) < 0.05 * peg * 3, "left-out half of a pattern: three pegs stay, volume " + std::to_string(r.game.c.volume));
        feat(p, "dot")->bakeOnly = false;
        p.features.back().bakeOnly = true;
        LeftOut s = leaveOut(p, "left-out pattern");
        check(madeBy(s.game, "peg") && madeBy(s.game, "dot") && !madeBy(s.game, "linear1"), "left-out pattern: only the copies go");
    }
    {
        // Assemblies: a component left out, the others where the mates put them, and a part's own left-out feature.
        const std::filesystem::path dir = std::filesystem::temp_directory_path() / "anvil_leftout_test";
        std::filesystem::create_directories(dir);
        Part base = plate(), pin;
        prim(base, "boss", Shape::Cylinder, Op::Union, 0.6, 0.6, 0.2, 0.2, 0.1);
        feat(base, "boss")->bakeOnly = true;
        prim(pin, "pin", Shape::Cylinder, Op::Base, 0, 0, 0, 0.25, 1);
        std::string err;
        check(saveProject(base, (dir / "base.anv").string(), &err) && saveProject(pin, (dir / "pin.anv").string(), &err), "left-out assembly: parts saved " + err);
        Part a;
        a.assembly = true;
        a.folder = dir.string();
        Feature c1; c1.id = "comp1"; c1.kind = Kind::Component; c1.op = Op::NewBody; c1.file = "base.anv"; c1.fixed = true; c1.x = c1.y = c1.z = 0; c1.a = c1.b = c1.c = 0;
        Feature c2 = c1; c2.id = "comp2"; c2.file = "pin.anv"; c2.fixed = false; c2.x = 5; c2.y = 3; c2.z = 1;
        Feature c3 = c2; c3.id = "comp3"; c3.x = -5;
        Feature m1; m1.id = "mate1"; m1.kind = Kind::Mate; m1.mateType = Feature::kMateCoincident; m1.mateFaces = {"comp1/" + face(base, "plate", "top"), "comp2/" + face(pin, "pin", "bottom")}; m1.c = 0;
        Feature m2 = m1; m2.id = "mate2"; m2.mateFaces = {"comp2/" + face(pin, "pin", "top"), "comp3/" + face(pin, "pin", "bottom")}; // the third stands on the second
        a.features = {c1, c2, c3, m1, m2};
        LeftOut r = leaveOut(a, "left-out boss in a component");
        check(madeBy(r.game, "comp3") && madeBy(r.game, "comp1"), "left-out boss in a component: the components stay");
        bool boss = false, bossWhole = false;
        for (const FaceStat& f : r.game.m.faces) boss = boss || f.root.rfind("comp1/boss", 0) == 0;
        for (const FaceStat& f : r.whole.m.faces) bossWhole = bossWhole || f.root.rfind("comp1/boss", 0) == 0;
        check(bossWhole && !boss, "left-out boss in a component: only the component's game mesh lacks it");
        feat(a, "comp2")->bakeOnly = true;
        LeftOut s = leaveOut(a, "left-out component");
        auto low = [](const Out& o) { double z = 1e9; for (size_t t = 0; t < o.m.triFace.size(); ++t) if (o.m.faces[o.m.triFace[t]].root.rfind("comp3/", 0) == 0) for (int k = 0; k < 3; ++k) z = std::min(z, (double)o.m.verts[o.m.idx[t * 3 + k]].p[2]); return z; };
        check(!madeBy(s.game, "comp2") && std::abs(low(s.game) - 1.2) < 1e-4 && std::abs(low(s.whole) - 1.2) < 1e-4, "left-out component: the one standing on it stays where it was, at " + std::to_string(low(s.game)));
        Part withBlend = plate();
        withBlend.features.push_back(blend("fillet1", Kind::Fillet, 0.05, {{face(withBlend, "plate", "top"), face(withBlend, "plate", "right")}}));
        check(saveProject(withBlend, (dir / "round.anv").string(), &err), "left-out assembly: round part saved " + err);
        feat(a, "comp1")->file = "round.anv";
        check(blendRoot(a, "comp1/fillet1/x") && !blendRoot(a, "comp1/plate/x") && !blendRoot(a, "comp9/fillet1/x"), "a blend is known by its face's name inside a component");
    }
    {
        // What can't be built without it says so instead of vanishing.
        Part p = plate();
        prim(p, "boss", Shape::Block, Op::Union, 0, 0, 0.2, 0.5, 0.5, 0.1);
        feat(p, "plate")->bakeOnly = feat(p, "boss")->bakeOnly = true;
        Build all = rebuild(p), game = rebuild(gameMeshPart(all));
        check(all.ok && (!game.ok || game.shape.IsNull()), "everything left out leaves no game shape");
    }
}

static void shadingTests() {
    std::puts("[S] Shading nodes");
    Part part;
    part.variables.push_back({"wear", "0.25"});
    Material m;
    m.name = "steel";
    m.color[0] = 0.5; m.metallic = 1; m.roughness = 0.3;
    m.graph = defaultShaderGraph(m);
    check(m.graph.nodes.size() == 2 && m.graph.links.size() == 1 && outputPrincipled(m.graph), "shading: Use nodes starts as a Principled BSDF into the output");
    const ShaderNode* p = outputPrincipled(m.graph);
    const int bsdf = p ? p->id : 0;
    int out = 0;
    for (const ShaderNode& n : m.graph.nodes) if (n.type == "output") out = n.id;
    {
        Material back = m;
        back.metallic = 0; back.color[0] = 0;
        syncPlainFromGraph(back);
        check(std::abs(back.metallic - 1) < 1e-6 && std::abs(back.color[0] - 0.5) < 1e-4, "shading: the Principled node's values go back to the plain material, color " + std::to_string(back.color[0]));
    }
    // Every node type, each linked where it can be, so the code has every node's form.
    ShaderGraph& g = m.graph;
    std::string why;
    int prev = 0;
    std::vector<int> all;
    for (const NodeDef& d : shaderNodeDefs()) {
        if (std::string(d.type) == "output" || std::string(d.type) == "principled") continue;
        const int id = addShaderNode(g, d.type, 0, 0);
        check(id > 0, std::string("shading: add a ") + d.label);
        all.push_back(id);
        if (std::string(d.type) == "ramp") findShaderNode(g, id)->stops.push_back({0.5f, 1, 0, 0});
        // Its first value output into the next node's first value input, a chain through them all.
        if (prev && !d.inputs.empty() && d.inputs[0].kind != SocketKind::Shader) {
            const NodeDef* pd = shaderNodeDef(findShaderNode(g, prev)->type);
            for (const SocketDef& s : pd->outputs)
                if (s.kind != SocketKind::Shader) { check(linkShaderNodes(g, prev, s.name, id, d.inputs[0].name, &why), std::string("shading: link into ") + d.label + ": " + why); break; }
        }
        bool values = false;
        for (const SocketDef& s : d.outputs) values = values || s.kind != SocketKind::Shader;
        if (values) prev = id;
    }
    {
        // The Glass BSDF: the plain values follow it, for the normal view, the list's icon and the export.
        Material pane;
        const int glass = addShaderNode(pane.graph, "glass", 0, 0), out = addShaderNode(pane.graph, "output", 0, 0);
        check(linkShaderNodes(pane.graph, glass, "BSDF", out, "Surface", &why), "shading: glass into the output: " + why);
        findShaderNode(pane.graph, glass)->values["Roughness"] = {0.2f, 0.2f, 0.2f};
        syncPlainFromGraph(pane);
        check(pane.transparency == 1 && pane.metallic == 0 && std::abs(pane.roughness - 0.2) < 1e-6 && std::abs(pane.ior - 1.5) < 1e-6 && pane.color[0] == 1, "shading: a Glass BSDF makes the plain material clear glass");
    }
    // A bump from a noise into the BSDF's normal, a mix of shaders into the output, an expression.
    const int noise = addShaderNode(g, "noise", 0, 0), bump = addShaderNode(g, "bump", 0, 0), mix = addShaderNode(g, "mixshader", 0, 0), em = addShaderNode(g, "emission", 0, 0);
    check(linkShaderNodes(g, noise, "Fac", bump, "Height", &why) && linkShaderNodes(g, bump, "Normal", bsdf, "Normal", &why), "shading: bump links " + why);
    check(linkShaderNodes(g, bsdf, "BSDF", mix, "Shader A", &why) && linkShaderNodes(g, em, "Emission", mix, "Shader B", &why) &&
              linkShaderNodes(g, mix, "Shader", out, "Surface", &why), "shading: mix shader links " + why);
    check(linkShaderNodes(g, prev, shaderNodeDef(findShaderNode(g, prev)->type)->outputs[0].name, mix, "Fac", &why), "shading: the chain drives the mix " + why);
    findShaderNode(g, noise)->exprs["Scale"] = "wear * 8";
    // What linking refuses.
    check(!linkShaderNodes(g, mix, "Shader", noise, "Scale", &why), "shading: a shader into a value is refused");
    check(!linkShaderNodes(g, bump, "Normal", noise, "Vector", &why) && why.find("loop") != std::string::npos, "shading: a bump into its own height's noise is a loop");
    check(!linkShaderNodes(g, mix, "Shader", bsdf, "Normal", &why), "shading: a shader into a normal is refused");
    {
        // A plain loop: a math node into itself through another.
        ShaderGraph l;
        const int a = addShaderNode(l, "math", 0, 0), b = addShaderNode(l, "math", 0, 0);
        check(linkShaderNodes(l, a, "Value", b, "A", &why), "shading: math into math");
        check(!linkShaderNodes(l, b, "Value", a, "A", &why) && why.find("loop") != std::string::npos, "shading: a loop is refused: " + why);
    }
    ShaderCode code = shaderCode(part, {&g});
    check(code.errors.empty(), "shading: the code has no errors" + (code.errors.empty() ? std::string() : ": " + code.errors[0]));
    check(code.glsl.find("void nodeMaterial(") != std::string::npos && code.glsl.find("void nodes0(") != std::string::npos && code.glsl.find("float height0_") != std::string::npos,
          "shading: the code has the dispatcher, the graph and the bump's height");
    check(code.params.size() > 20, "shading: unlinked values go to the parameters, " + std::to_string(code.params.size()));
    bool found = false;
    for (float v : code.params) found = found || std::abs(v - 2.0f) < 1e-6f;
    check(found, "shading: the scale expression wear * 8 is worked out to 2");
    {
        // Changing a value keeps the code, so nothing recompiles.
        ShaderGraph g2 = g;
        findShaderNode(g2, bsdf)->values["Roughness"] = {0.9f, 0.9f, 0.9f};
        ShaderCode c2 = shaderCode(part, {&g2});
        check(c2.glsl == code.glsl && c2.params != code.params, "shading: a value change changes only the parameters");
        findShaderNode(g2, noise)->exprs["Scale"] = "nothere + 1";
        check(!shaderCode(part, {&g2}).errors.empty(), "shading: an expression that doesn't read is an error");
    }
    { // The arrow keys: a value into a noise with two linked outputs, Color to one node, Fac to a hub of three; the last two into e.
        ShaderGraph w;
        const int a = addShaderNode(w, "value", 0, 0), n = addShaderNode(w, "noise", 300, 0), m1 = addShaderNode(w, "math", 600, 0), m2 = addShaderNode(w, "math", 600, 300), m3 = addShaderNode(w, "math", 600, 600),
                  inv = addShaderNode(w, "invert", 600, 900), e = addShaderNode(w, "math", 900, 300);
        std::string bad;
        const bool made = linkShaderNodes(w, a, "Value", n, "Scale", &bad) && linkShaderNodes(w, n, "Fac", m3, "A", &bad) && linkShaderNodes(w, n, "Fac", m1, "A", &bad) && linkShaderNodes(w, n, "Fac", m2, "A", &bad) &&
                          linkShaderNodes(w, n, "Color", inv, "Color", &bad) && linkShaderNodes(w, m2, "Value", e, "A", &bad) && linkShaderNodes(w, m3, "Value", e, "B", &bad);
        check(made, "shading walk: its graph is linked " + bad);
        const auto hub = shaderLinksFrom(w, n, "Fac");
        check(hub.size() == 3 && hub[0]->to == m1 && hub[1]->to == m2 && hub[2]->to == m3, "shading walk: a hub's links go by height");
        ShaderWalk walk;
        auto on = [&](ShaderWalk::Stop stop, const std::string& socket) { return walk.stop == stop && walk.socket == socket; };
        check(shaderWalk(w, walk, a, 0, 1) == a && walk.stop == ShaderWalk::OnNode, "shading walk: up and down do nothing on a node");
        check(shaderWalk(w, walk, a, 1, 0) == n && walk.stop == ShaderWalk::OnNode, "shading walk: one output with one link goes straight to the next node");
        check(shaderWalk(w, walk, n, 1, 0) == n && on(ShaderWalk::OnPoint, "Fac"), "shading walk: two outputs stop at the top one");
        check(shaderWalk(w, walk, n, 0, 1) == n && on(ShaderWalk::OnPoint, "Color") && shaderWalk(w, walk, n, 0, 1) == n && on(ShaderWalk::OnPoint, "Color"), "shading walk: down takes the next output, and stops at the last");
        check(shaderWalk(w, walk, n, 0, -1) == n && shaderWalk(w, walk, n, 1, 0) == n && on(ShaderWalk::OnHub, "Fac") && walk.to == m1, "shading walk: an output with several links goes on to its hub");
        check(shaderWalk(w, walk, n, 0, 1) == n && walk.to == m2 && shaderWalk(w, walk, n, 1, 0) == m2 && walk.stop == ShaderWalk::OnNode, "shading walk: the hub's chosen point leads to its node");
        check(shaderWalk(w, walk, m2, 1, 0) == e && shaderWalk(w, walk, e, -1, 0) == m2 && shaderWalk(w, walk, m2, -1, 0) == n && shaderWalk(w, walk, n, -1, 0) == a, "shading walk: left goes straight back along the path, past nodes with a choice");
        check(shaderWalk(w, walk, a, 1, 0) == n && shaderWalk(w, walk, n, 1, 0) == n && on(ShaderWalk::OnPoint, "Fac") && shaderWalk(w, walk, n, 1, 0) == n && walk.to == m2, "shading walk: the last choices are offered first");
        check(shaderWalk(w, walk, n, -1, 0) == n && on(ShaderWalk::OnPoint, "Fac") && shaderWalk(w, walk, n, -1, 0) == n && walk.stop == ShaderWalk::OnNode, "shading walk: left steps back off the hub, then off the point");
        check(shaderWalk(w, walk, e, -1, 0) == e && on(ShaderWalk::OnPoint, "A") && walk.side == -1 && shaderWalk(w, walk, e, 0, 1) == e && shaderWalk(w, walk, e, -1, 0) == m3, "shading walk: several inputs offer a choice going left");
        check(shaderWalk(w, walk, m3, 1, 0) == e, "shading walk: right goes back when the path came leftward");
        shaderWalk(w, walk, n, 1, 0); shaderWalk(w, walk, n, 1, 0);
        ShaderGraph cut = w;
        std::erase_if(cut.links, [&](const ShaderLink& l) { return l.from == n; });
        check(shaderWalk(cut, walk, n, 1, 0) == n && walk.stop == ShaderWalk::OnNode, "shading walk: links gone from under it are no trouble");
        check(shaderDownstream(w, {m2}) == std::set<int>{m2, e} && shaderDownstream(w, {a}).size() == 7, "shading: a node's path down its links");

        // Reroute points: put on a link they change nothing, are walked through, and join their wires when deleted.
        ShaderGraph r = w;
        size_t on1 = 0;
        for (size_t k = 0; k < r.links.size(); ++k) if (r.links[k].from == n && r.links[k].to == m2) on1 = k;
        r.links[on1].place = 1;
        const int p = rerouteShaderLink(r, on1, 500, 100);
        check(p && r.links.size() == w.links.size() + 1 && findShaderNode(r, p)->type == "reroutefloat" && shaderLinksFrom(r, n, "Fac")[0]->to == p, "reroute: on a link, of its kind, at its place on the hub");
        ShaderWalk past;
        shaderWalk(r, past, n, 1, 0); shaderWalk(r, past, n, 1, 0);
        check(past.to == p && shaderWalk(r, past, n, 1, 0) == m2, "reroute: the arrow keys pass it");
        check(shaderSourceInto(r, m2, "A") && shaderSourceInto(r, m2, "A")->from == n, "reroute: what feeds an input is found past it");
        const int q = rerouteShaderLink(r, r.links.size() - 1, 550, 100);
        check(linkShaderNodes(r, n, "Color", p, "Input", &bad) && findShaderNode(r, p)->type == "reroutecolor" && findShaderNode(r, q)->type == "reroutecolor", "reroute: takes the kind linked into it, and those after it too " + bad);
        const int glass = addShaderNode(r, "glass", 0, 0);
        check(!linkShaderNodes(r, glass, "BSDF", p, "Input", &bad) && findShaderNode(r, p)->type == "reroutecolor", "reroute: a shader is refused when it leads to a value");
        removeShaderNode(r, q);
        removeShaderNode(r, p);
        check(shaderLinkInto(r, m2, "A") && shaderLinkInto(r, m2, "A")->from == n && r.links.size() == w.links.size(), "reroute: deleted, its wires join again");
        const int sr = addShaderNode(r, "reroutefloat", 0, 0), rout = addShaderNode(r, "output", 0, 0);
        check(linkShaderNodes(r, sr, "Output", rout, "Surface", &bad) && findShaderNode(r, sr)->type == "rerouteshader" && linkShaderNodes(r, glass, "BSDF", sr, "Input", &bad), "reroute: a loose one takes the kind it is linked to " + bad);
        Material through;
        through.graph = r;
        syncPlainFromGraph(through);
        check(through.transparency == 1, "reroute: the plain values read the surface past it");
        const std::string glsl = shaderCode(part, {&r}).glsl;
        check(glsl.find("    b = v0_" + std::to_string(glass) + "_0;") != std::string::npos, "reroute: hands its input on in the code");
        // The same code and values with a point on every link, or the shader compiles again and the app stalls.
        for (ShaderGraph (*make)() : {shaderShowcaseGraph, shaderWornPaintGraph, shaderConcreteGraph}) {
            const ShaderGraph straight = make();
            ShaderGraph bent = straight;
            for (size_t k = straight.links.size(); k-- > 0;) rerouteShaderLink(bent, k, 0, 0);
            const ShaderCode before = shaderCode(part, {&straight}), after = shaderCode(part, {&bent});
            check(bent.links.size() == 2 * straight.links.size() && before.glsl == after.glsl && before.params == after.params, "reroute: points on every link leave the shader's code as it was");
        }

        // A dropped wire's new node: the socket it gets.
        auto fit = [](const char* type, SocketKind kind, bool output) { const SocketDef* s = shaderFittingSocket(*shaderNodeDef(type), kind, output); return std::string(s ? s->name : ""); };
        check(fit("bump", SocketKind::Float, false) == "Height" && fit("mixcolor", SocketKind::Color, false) == "A" && fit("principled", SocketKind::Vector, false) == "Normal" && fit("mixshader", SocketKind::Shader, false) == "Shader A" &&
                  fit("mixshader", SocketKind::Color, false) == "Fac" && fit("value", SocketKind::Float, false) == "Value" && fit("rgb", SocketKind::Shader, false).empty() && fit("noise", SocketKind::Color, true) == "Color" && fit("noise", SocketKind::Shader, true).empty(),
              "shading: a new node takes a dropped wire on its main input, or the one that fits");
        for (const NodeDef& k : shaderNodeDefs()) check(k.inputs.empty() || shaderMainInput(k), std::string("shading: a main input for ") + k.label);
    }
    // Save and load, with two hub points put in the user's order.
    m.graph.links[0].place = 2;
    m.graph.links[1].place = 1;
    part.materials.push_back(m);
    Part loaded;
    std::string error;
    check(parseProject(serializeProject(part), loaded, &error), "shading: the part with nodes loads: " + error);
    if (loaded.materials.size() == 1) {
        const ShaderGraph& lg = loaded.materials[0].graph;
        check(lg.nodes.size() == g.nodes.size() && lg.links.size() == g.links.size() && lg.nextId == g.nextId, "shading: the graph comes back whole");
        check(lg.links[0].place == 2 && lg.links[1].place == 1 && lg.links.back().place == 0, "shading: hub points keep the user's order");
        check(shaderCode(loaded, {&lg}).glsl == code.glsl && shaderCode(loaded, {&lg}).params == code.params, "shading: the loaded graph makes the same code");
        check(serializeProject(loaded) == serializeProject(part), "shading: saving it again gives the same file");
    } else check(false, "shading: the material comes back");
    {
        // The material preview: lit by an even white room of radiance 1, a white rough shape reads near 1, brighter light
        // reads brighter by as much, and each shape stands where it should.
        const std::vector<float> white(size_t(64) * 32 * 3, 1.0f);
        const PreviewLight one = previewLight(white, 64, 32, 1), two = previewLight(white, 64, 32, 2);
        for (PreviewShape shape : {PreviewShape::Face, PreviewShape::Ball, PreviewShape::Cube}) {
            const std::string name = shape == PreviewShape::Face ? "square" : shape == PreviewShape::Ball ? "ball" : "cube";
            std::vector<PreviewPoint> pts = previewPoints(shape);
            const double part = double(pts.size()) / (double(kPreviewW) * kPreviewH * kPreviewSamples * kPreviewSamples);
            check(part > 0.12 && part < 0.45, "preview: the " + name + " fills a fair part of the picture, " + std::to_string(part));
            bool sound = true;
            for (PreviewPoint& p : pts) {
                const float len = p.n[0] * p.n[0] + p.n[1] * p.n[1] + p.n[2] * p.n[2], across = p.n[0] * p.t[0] + p.n[1] * p.t[1] + p.n[2] * p.t[2];
                sound = sound && std::abs(len - 1) < 1e-3f && std::abs(across) < 1e-3f && p.uv[0] > -0.01f && p.uv[0] < 1.01f && p.uv[1] > -0.01f && p.uv[1] < 1.01f;
                for (float& b : p.base) b = 1;
                p.rough = 1;
            }
            check(sound, "preview: the " + name + "'s normals, tangents and UVs");
            const std::vector<float> a = previewRender(shape, one, pts, 0, 1.45f), b = previewRender(shape, two, pts, 0, 1.45f);
            const size_t mid = (size_t(kPreviewH / 2) * kPreviewW + kPreviewW / 2) * 3;
            check(a[mid] > 0.5f && a[mid] < 1.1f, "preview: a white " + name + " in a white room is " + std::to_string(a[mid]));
            check(std::abs(b[mid] / a[mid] - 2) < 0.02f, "preview: twice the light, twice the " + name);
            bool finite = true;
            for (float v : a) finite = finite && std::isfinite(v) && v >= 0;
            check(finite, "preview: every pixel round the " + name + " is a color");
            // An icon holds the shape alone and whole: its frame's outermost samples are clear. A wide picture keeps its height.
            const PreviewSize icon{96, 96, true}, wide{600, 178, false};
            const std::vector<PreviewPoint> alone = previewPoints(shape, icon);
            const int N = 96 * kPreviewSamples;
            int edge = 0;
            for (const PreviewPoint& p : alone) { const int x = p.sample % N, y = p.sample / N; edge += x == 0 || y == 0 || x == N - 1 || y == N - 1; }
            check(edge == 0 && alone.size() > size_t(N) * N / 2, "preview: the " + name + "'s icon holds it whole, " + std::to_string(edge) + " at its edge, " + std::to_string(alone.size()) + " points");
            check(std::abs((double)previewPoints(shape, wide).size() / pts.size() - 1) < 0.02, "preview: a wider picture shows more floor, not a bigger " + name);
            // Under the scene's own lamp it's Blender's picture of the user's scene: a light tile, a dark one, the shadow.
            if (shape == PreviewShape::Cube) continue;
            for (PreviewPoint& p : pts) { p.base[0] = 0.6f; p.base[1] = 0.1f; p.base[2] = 0.05f; p.rough = 0.4f; }
            const std::vector<float> own = previewRender(shape, previewOwnLight(), pts, 0, 1.5f);
            const bool ball = shape == PreviewShape::Ball;
            const float want[4][3] = {{12, 165, 0.271f}, {20, 25, 0.036f}, {228, 108, ball ? 0.007f : 0.010f}, {162, 62, ball ? 0.072f : 0.039f}};
            for (const auto& w : want) {
                const float got = own[(size_t(w[1]) * kPreviewW + size_t(w[0])) * 3 + 1];
                check(std::abs(got - w[2]) < 0.004f + 0.05f * w[2], "preview: Blender has " + std::to_string(w[2]) + " at " + std::to_string((int)w[0]) + "," + std::to_string((int)w[1]) + " with the " + name + ", this " + std::to_string(got));
            }
        }
    }
    {
        // Node names, pins, and values back to the last save.
        Part saved = part;
        ShaderGraph& sg = saved.materials[0].graph;
        findShaderNode(sg, noise)->name = "Rust size";
        pinShader(sg, bsdf, "Roughness", true);
        pinShader(sg, noise, "", true);
        saved.colorVars.push_back({"paint", 0xFF2040A0});
        const std::string mat = saved.materials[0].name;
        Part now;
        check(parseProject(serializeProject(saved), now, &error) && serializeProject(now) == serializeProject(saved), "shading: names and pins are saved: " + error);
        ShaderGraph& ng = now.materials[0].graph;
        check(shaderNodeName(*findShaderNode(ng, noise)) == "Rust size" && shaderNodeName(*findShaderNode(ng, bsdf)) == "Principled BSDF", "shading: a node shows its own name, else its type's");
        check(ng.pins.size() == 2 && shaderPinned(ng, noise, "") && shaderPinned(ng, bsdf, "Roughness") && !shaderPinned(ng, bsdf, ""), "shading: pins come back, whole nodes and single values");
        check(shaderCode(now, {&ng}).glsl == code.glsl, "shading: a name or a pin changes no code");
        check(shaderSinceSave(now, saved, mat, bsdf, "") == ShaderSaved::Same && !resetShaderToSaved(now, saved, mat, bsdf, ""), "shading: nothing to reset right after saving");
        const std::string asSaved = serializeProject(now);
        findShaderNode(ng, bsdf)->values["Roughness"] = {0.91f, 0.91f, 0.91f};
        findShaderNode(ng, bsdf)->values["Metallic"] = {0.77f, 0.77f, 0.77f};
        findShaderNode(ng, noise)->exprs["Scale"] = "3";
        now.colorLinks[shaderColorKey(mat, bsdf, "Emission")] = "paint";
        check(resetShaderToSaved(now, saved, mat, bsdf, "Roughness") && shaderSinceSave(now, saved, mat, bsdf, "Roughness") == ShaderSaved::Same && findShaderNode(ng, bsdf)->values["Metallic"][0] == 0.77f, "shading: one value resets alone");
        now.materials[0].name = "Renamed"; // not saved yet under that name
        renameShaderColorLinks(now, mat, "Renamed");
        check(resetShaderToSaved(now, saved, "Renamed", bsdf, "") && resetShaderToSaved(now, saved, "Renamed", noise, ""), "shading: a renamed material still finds its saved values");
        now.materials[0].name = mat;
        check(serializeProject(now) == asSaved, "shading: a reset gives back exactly what was saved, expressions and color variables too");
        const int fresh = addShaderNode(ng, "noise", 0, 0);
        check(shaderSinceSave(now, saved, mat, fresh, "") == ShaderSaved::NotSaved && !resetShaderToSaved(now, saved, mat, fresh, "Scale"), "shading: a node newer than the save has nothing to go back to");
        removeShaderNode(ng, noise);
        check(ng.pins.size() == 1, "shading: a deleted node's pins go with it");
    }
    {
        // The showcase: every node type, every link made, and every node reached from the output.
        const ShaderGraph s = shaderShowcaseGraph();
        std::set<std::string> types;
        for (const ShaderNode& n : s.nodes) types.insert(n.type);
        check(types.size() == shaderNodeDefs().size(), "shading: the showcase has every node type, " + std::to_string(types.size()) + " of " + std::to_string(shaderNodeDefs().size()));
        check(s.links.size() == 38, "shading: the showcase made its 38 links, " + std::to_string(s.links.size()));
        {
            // The canvas lights what feeds a node: everything up its links, nothing beside or after it.
            ShaderGraph u;
            const int a = addShaderNode(u, "noise", 0, 0), b = addShaderNode(u, "ramp", 0, 0), c = addShaderNode(u, "principled", 0, 0), d = addShaderNode(u, "noise", 0, 0);
            const bool linked = linkShaderNodes(u, a, "Fac", b, "Fac", nullptr) && linkShaderNodes(u, b, "Color", c, "Base Color", nullptr) && linkShaderNodes(u, d, "Fac", c, "Roughness", nullptr);
            check(linked && shaderUpstream(u, {c}) == std::set<int>{a, b, c, d} && shaderUpstream(u, {b}) == std::set<int>{a, b} && shaderUpstream(u, {}).empty(), "shading: a node's path up its links");
        }
        const ShaderCode sc = shaderCode(part, {&s});
        check(sc.glsl.find("imageTex(-1") == std::string::npos, "shading: an Image Texture without a file reads no image"); // a constant -1 index doesn't compile
        if (const char* dump = std::getenv("ANVIL_DUMP_GLSL")) if (FILE* f = std::fopen(dump, "w")) { std::fputs(sc.glsl.c_str(), f); std::fclose(f); }
        check(sc.errors.empty(), "shading: the showcase's code has no errors");
        // An input's own code written in the middle of the line using it (the first GPU check found that).
        check(sc.glsl.find("=     ") == std::string::npos && sc.glsl.find("\nv0_") == std::string::npos, "shading: each node's line is whole");
        int reached = 0;
        for (const ShaderNode& n : s.nodes) reached += n.type == "output" || sc.glsl.find("v0_" + std::to_string(n.id) + "_") != std::string::npos;
        check(reached == (int)s.nodes.size(), "shading: every showcase node is in the code, " + std::to_string(reached) + " of " + std::to_string(s.nodes.size()));
    }
    {
        // Baking's CPU side: the atlas texels a block's mesh covers, padding, and the FBX's links to the maps.
        Part block;
        prim(block, "cube1", Shape::Block, Op::Base, 0, 0, 0, 2, 1, 0.5);
        Out o = make(block);
        if (o.m.ok) {
            const int size = 256;
            const std::vector<BakeTexel> texels = bakeTexels(o.m, size, [](int) { return 0; });
            double uvArea = 0;
            for (size_t i = 0; i + 2 < o.m.idx.size(); i += 3) {
                const Vert &a = o.m.verts[o.m.idx[i]], &b = o.m.verts[o.m.idx[i + 1]], &c = o.m.verts[o.m.idx[i + 2]];
                uvArea += std::abs((b.uv[0] - a.uv[0]) * (c.uv[1] - a.uv[1]) - (c.uv[0] - a.uv[0]) * (b.uv[1] - a.uv[1])) / 2;
            }
            const double want = uvArea * size * size;
            check(std::abs((double)texels.size() - want) < 0.03 * want + 200, "bake: the texels cover the UV islands, " + std::to_string(texels.size()) + " for " + std::to_string(want));
            std::set<int> pixels;
            bool frames = true;
            for (const BakeTexel& t : texels) {
                pixels.insert(t.pixel);
                const double nt = t.n[0] * t.t[0] + t.n[1] * t.t[1] + t.n[2] * t.t[2], tl = t.t[0] * t.t[0] + t.t[1] * t.t[1] + t.t[2] * t.t[2];
                frames = frames && std::abs(nt) < 1e-4 && std::abs(tl - 1) < 1e-4 && (t.sign == 1 || t.sign == -1);
            }
            check(pixels.size() == texels.size(), "bake: one texel per pixel");
            check(frames, "bake: each texel has a unit tangent square to its normal");
            // The tangent follows +u: a step along it moves the UV right.
            {
                const BakeTexel& t = texels[texels.size() / 2];
                bool along = false;
                for (size_t i = 0; i + 2 < o.m.idx.size() && !along; i += 3)
                    for (int k = 0; k < 3 && !along; ++k) {
                        const Vert &a = o.m.verts[o.m.idx[i + k]], &b = o.m.verts[o.m.idx[i + (k + 1) % 3]];
                        const double dp[3] = {b.p[0] - a.p[0], b.p[1] - a.p[1], b.p[2] - a.p[2]};
                        const double du = b.uv[0] - a.uv[0], len = std::sqrt(dp[0] * dp[0] + dp[1] * dp[1] + dp[2] * dp[2]);
                        const bool sameFace = std::abs(a.n[0] - t.n[0]) + std::abs(a.n[1] - t.n[1]) + std::abs(a.n[2] - t.n[2]) < 1e-6;
                        if (len > 0 && sameFace && std::abs(du) > 1e-6) along = (dp[0] * t.t[0] + dp[1] * t.t[1] + dp[2] * t.t[2]) * du > 0;
                    }
                check(along, "bake: the tangent points along +u");
            }
            // Padding: a pixel next to an island takes its neighbor's value; far ones stay empty.
            std::vector<float> img(size_t(size) * size, 0.0f);
            std::vector<unsigned char> mask(img.size(), 0);
            for (const BakeTexel& t : texels) { img[t.pixel] = 1; mask[t.pixel] = 1; }
            size_t before = 0, after = 0;
            for (unsigned char m : mask) before += m;
            dilateMap(img, mask, size, 1, 2);
            for (unsigned char m : mask) after += m;
            bool ones = true;
            for (size_t i = 0; i < img.size(); ++i) if (mask[i]) ones = ones && std::abs(img[i] - 1) < 1e-6f;
            check(after > before && ones, "bake: padding grows the islands with their values, " + std::to_string(before) + " to " + std::to_string(after) + " pixels");
            // The FBX links the maps to the node material only.
            for (FaceStat& f : o.m.faces) f.material = m;
            FbxTextures maps;
            maps.baseColor = "bake_BaseColor.png";
            maps.normal = "bake_Normal.png";
            std::string err;
            const std::string file = g_outDir + "/bake_links.fbx";
            check(writeFbx(o.m, file, &err, true, &maps), "bake: FBX with maps: " + err);
            std::ifstream in(file, std::ios::binary);
            const std::string bytes((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
            check(bytes.find("bake_BaseColor.png") != std::string::npos && bytes.find("NormalMap") != std::string::npos && bytes.find("DiffuseColor") != std::string::npos &&
                      bytes.find("TextureVideoClip") != std::string::npos, "bake: the FBX names the maps and the properties they feed");
        } else check(false, "bake: the block meshes");
    }
    {
        // Image Texture: its file listed for the tracer, read at the UVs unless linked, and kept by saving.
        Part ip;
        Material im;
        im.name = "wood";
        im.graph = defaultShaderGraph(im);
        const int img = addShaderNode(im.graph, "image", -300, 0);
        findShaderNode(im.graph, img)->file = "C:/textures/wood planks.png";
        check(linkShaderNodes(im.graph, img, "Color", outputPrincipled(im.graph)->id, "Base Color", &why), "image: links to the base color " + why);
        const ShaderCode ic = shaderCode(ip, {&im.graph});
        check(ic.images.size() == 1 && ic.images[0] == "C:/textures/wood planks.png" && ic.glsl.find("imageTex(0, vec3(UV, 0.0).xy)") != std::string::npos &&
                  ic.glsl.find("srgbToLinear(") != std::string::npos, "image: the code reads image 0 at the UVs, as sRGB");
        findShaderNode(im.graph, img)->option = 1;
        check(shaderCode(ip, {&im.graph}).glsl.find("srgbToLinear(v0_") == std::string::npos, "image: Non-Color reads the values as they are");
        ip.materials.push_back(im);
        Part back;
        std::string error;
        check(parseProject(serializeProject(ip), back, &error) && back.materials.size() == 1 && findShaderNode(back.materials[0].graph, img) &&
                  findShaderNode(back.materials[0].graph, img)->file == "C:/textures/wood planks.png", "image: the file comes back from the saved part " + error);
    }
    {
        // Edge Wear probes the scene in meters, its radius in the part's units; the worn paint example uses it and
        // compiles whole, every link made.
        Part ep;
        Material wm;
        wm.name = "Worn";
        wm.graph = shaderWornPaintGraph();
        const ShaderCode wc = shaderCode(ep, {&wm.graph});
        check(wc.errors.empty() && wc.glsl.find("edgeWearAt(0, P / unitScale, normalize(N), prm[") != std::string::npos, "edge wear: the example reads Edge Wear at the surface");
        check(wm.graph.links.size() == 36, "edge wear: the example made its 36 links, " + std::to_string(wm.graph.links.size()));
        {
            // The galvanized example: every link made (colors into vectors included), and it compiles.
            Material gm;
            gm.name = "Galvanized";
            gm.graph = shaderGalvanizedGraph();
            const ShaderCode gc = shaderCode(ep, {&gm.graph});
            check(gm.graph.links.size() == 34, "galvanized: the example made its 34 links, " + std::to_string(gm.graph.links.size()));
            check(gc.errors.empty() && gc.glsl.find("voronoiF1(") != std::string::npos, "galvanized: compiles, with its spangles");
            check(gc.glsl.find("= voronoiEdge(") != std::string::npos, "galvanized: its plates' bevels use Voronoi's Distance to Edge");
        }
        {
            // The concrete example: every input it names exists (a link or a value to one that doesn't is silently
            // dropped), and its streaks are kept by the normal view beside Edge Wear, traced once a point.
            const ShaderGraph cg = shaderConcreteGraph();
            const ShaderCode cc = shaderCode(ep, {&cg});
            std::string bad;
            for (const ShaderNode& n : cg.nodes) {
                for (const auto& [name, value] : n.values) if (!shaderSocket(*shaderNodeDef(n.type), name, false)) bad += " " + n.type + "." + name;
                bool used = n.type == "output";
                for (const ShaderLink& l : cg.links) used = used || l.from == n.id;
                if (!used) bad += " " + n.type + " unused";
            }
            check(bad.empty(), "concrete: every node feeds another, every value has its input:" + bad);
            check(cg.links.size() == 76, "concrete: the example made its 76 links, " + std::to_string(cg.links.size()));
            check(cc.errors.empty() && cc.glsl.find("edgeWearAt(0, ") != std::string::npos && cc.glsl.find("streakEdgesAt(1, ") != std::string::npos &&
                      cc.glsl.find("streakEdgesAt(99, ") == std::string::npos, "concrete: compiles, its streaks traced once a point, in a slot the view keeps");
            // The weathered materials: every value an input's (a refused link leaves one that isn't), every node feeding
            // another, and at most two Edge Wear and Water Streaks, which is what the normal view keeps per pixel.
            for (const char* name : {"Rusted steel", "Leaking rust", "Scratched metal", "Scratched paint", "Weathered wood", "Peeling painted wood"}) {
                const Material* lm = nullptr;
                for (const Material& k : materialLibrary()) if (k.name == name) lm = &k;
                check(lm && !lm->graph.empty(), std::string("weathered: the library has ") + name);
                if (!lm) continue;
                std::string wrong;
                int traced = 0;
                for (const ShaderNode& n : lm->graph.nodes) {
                    for (const auto& [input, value] : n.values) if (!shaderSocket(*shaderNodeDef(n.type), input, false)) wrong += " " + n.type + "." + input;
                    bool used = n.type == "output";
                    for (const ShaderLink& l : lm->graph.links) used = used || l.from == n.id;
                    if (!used) wrong += " " + n.type + " unused";
                    traced += n.type == "edge" || n.type == "streaks";
                }
                const ShaderCode lc = shaderCode(ep, {&lm->graph});
                for (const auto& e : lc.errors) wrong += " " + e;
                check(wrong.empty() && traced <= 2, std::string("weathered: ") + name + " is whole, " + std::to_string(traced) + " traced nodes:" + wrong);
                // Leaks read the rust at each height through a function of its own, where Edge Wear isn't traced again.
                if (std::string(name) == "Leaking rust") {
                    const size_t from = lc.glsl.find("float source0_");
                    const std::string fn = from == std::string::npos ? std::string() : lc.glsl.substr(from, lc.glsl.find("\n}", from) - from);
                    check(!fn.empty() && fn.find("edgeWearAt(") == std::string::npos && lc.glsl.find("sourceColumn(") != std::string::npos, "weathered: leaks start from the rust, without tracing Edge Wear at each height");
                }
            }
            // Frames: each example's nodes stand in one frame of their own, frames apart; titles and text survive a save.
            for (const Material& k : materialLibrary()) {
                if (k.graph.frames.empty()) continue;
                std::string wrong;
                int outside = 0;
                for (const ShaderNode& n : k.graph.nodes) {
                    int in = 0;
                    for (const ShaderFrame& f : k.graph.frames) in += n.x >= f.x && n.x + kShaderNodeWidth <= f.x + f.w && n.y >= f.y + shaderFrameHead(f) - 0.5f && n.y + shaderNodeHeight(n) <= f.y + f.h;
                    if (!in) ++outside;
                    if (in > 1) wrong += " " + n.type + " in two frames";
                }
                for (const ShaderFrame& a : k.graph.frames) for (const ShaderFrame& b : k.graph.frames)
                    if (a.id < b.id && a.x < b.x + b.w && b.x < a.x + a.w && a.y < b.y + b.h && b.y < a.y + a.h) wrong += " " + a.title + " over " + b.title;
                check(wrong.empty() && outside == 2, "frames: " + k.name + " is framed but for its surface and output, " + std::to_string(outside) + " outside:" + wrong);
            }
            {
                Part fp;
                Material fm = wm;
                fm.graph.frames.push_back({fm.graph.nextId++, "A \\n title", "Two lines:\nthe second", 10, -20.5f, 300, 200, 0xC67CF8});
                fp.materials.push_back(fm);
                Part back;
                std::string why;
                const bool ok = parseProject(serializeProject(fp), back, &why) && back.materials.size() == 1 && back.materials[0].graph.frames.size() == fm.graph.frames.size();
                const ShaderFrame f = ok ? back.materials[0].graph.frames.back() : ShaderFrame();
                check(ok && f.title == "A \\n title" && f.text == "Two lines:\nthe second" && f.y == -20.5f && f.color == 0xC67CF8 && back.materials[0].graph.nextId == fm.graph.nextId, "frames: saved and read back whole " + why);
            }
            // Up is the node's option, and streaks under a Bump are worked out at each shifted point, never read back.
            ShaderGraph sg = defaultShaderGraph(wm);
            const int streaks = addShaderNode(sg, "streaks", 0, 0), bump = addShaderNode(sg, "bump", 0, 0);
            findShaderNode(sg, streaks)->option = 1;
            linkShaderNodes(sg, streaks, "Streaks", bump, "Height", nullptr);
            linkShaderNodes(sg, bump, "Normal", outputPrincipled(sg)->id, "Normal", nullptr);
            const ShaderCode sc = shaderCode(ep, {&sg});
            check(sc.glsl.find("streakEdgesAt(99, ") != std::string::npos && sc.glsl.find("vec3(0.0, 1.0, 0.0), ") != std::string::npos, "streaks: Y up, and traced apart inside Bump");
        }
        {
            // Its Bump reads the wear too: the rays are traced once per point, and the height function gets the value.
            size_t calls = 0;
            for (size_t at = wc.glsl.find("edgeWearAt(0,"); at != std::string::npos; at = wc.glsl.find("edgeWearAt(0,", at + 1)) ++calls;
            check(calls == 1, "edge wear: traced once per point, not again inside Bump, " + std::to_string(calls) + " calls");
        }
        {
            // Ctrl+Shift+click's preview: in the views' code only, a value as a flat glow, a shader as it is.
            ShaderGraph pg = shaderWornPaintGraph();
            int noiseId = 0, bsdfId = 0;
            for (const ShaderNode& n : pg.nodes) { if (n.type == "noise" && !noiseId) noiseId = n.id; if (n.type == "principled") bsdfId = n.id; }
            pg.previewNode = noiseId;
            pg.previewSocket = "Fac";
            const ShaderCode shownCode = shaderCode(ep, {&pg}, true), bakedCode = shaderCode(ep, {&pg});
            check(shownCode.errors.empty() && shownCode.glsl.find("preview0.emit = max(vec3(") != std::string::npos && shownCode.glsl.find("b = preview0;") != std::string::npos,
                  "preview: a node's value shown as a glow in the views");
            check(bakedCode.glsl == wc.glsl, "preview: the bake and the export get the material itself");
            pg.previewNode = bsdfId;
            pg.previewSocket = "BSDF";
            const ShaderCode shaderShown = shaderCode(ep, {&pg}, true);
            check(shaderShown.glsl == wc.glsl, "preview: the shader the output already shows, shown as it is");
            pg.previewSocket = "Nothing";
            check(shaderCode(ep, {&pg}, true).glsl == wc.glsl, "preview: an output that isn't there shows the material");
        }
        // Node colors through the app's color picker: sRGB in and out, linear in the node, variables followed, links
        // dropped with their node and moved with a renamed material.
        int mixId = 0, rampId = 0;
        for (const ShaderNode& n : wm.graph.nodes) { if (n.type == "mixcolor" && !mixId) mixId = n.id; if (n.type == "ramp" && !rampId) rampId = n.id; }
        ep.materials.push_back(wm);
        const std::string key = shaderColorKey("Worn", mixId, "A"), stop = shaderColorKey("Worn", rampId, "#1");
        unsigned c = 0;
        check(shaderColorAt(ep, key, c) && (c & 0xFFFFFFu) == ((unsigned)std::lround(shaderToSrgb(0.087f) * 255) | (unsigned)std::lround(shaderToSrgb(0.148f) * 255) << 8 |
                                                                (unsigned)std::lround(shaderToSrgb(0.106f) * 255) << 16), "node color: read as sRGB");
        setColorAt(ep, key, 0xFF0000FFu); // red
        const ShaderNode* mixNode = findShaderNode(ep.materials[0].graph, mixId);
        check(std::abs(mixNode->values.at("A")[0] - 1) < 1e-5f && mixNode->values.at("A")[1] < 1e-5f, "node color: written linear");
        check(!shaderColorAt(ep, shaderColorKey("Worn", rampId, "#2"), c) && !shaderColorAt(ep, shaderColorKey("Worn", mixId, "Fac"), c) && !shaderColorAt(ep, shaderColorKey("Gone", mixId, "A"), c),
              "node color: a missing stop, a number input or a missing material is no color");
        ep.colorVars.push_back({"Paint", 0xFF00FF00u});
        ep.colorLinks[stop] = "Paint";
        applyColorVars(ep);
        check(colorAt(ep, stop) == 0xFF00FF00u, "node color: a ramp stop follows its variable");
        renameShaderColorLinks(ep, "Worn", "Worn 2");
        check(ep.colorLinks.count(shaderColorKey("Worn 2", rampId, "#1")) && !ep.colorLinks.count(stop), "node color: its link follows a renamed material");
        ep.materials[0].name = "Worn 2";
        removeShaderNode(ep.materials[0].graph, rampId);
        applyColorVars(ep);
        check(ep.colorLinks.empty(), "node color: a link to a removed node goes");
    }
    removeShaderNode(g, mix);
    bool dangling = false;
    for (const ShaderLink& l : g.links) dangling = dangling || l.from == mix || l.to == mix;
    check(!dangling && !findShaderNode(g, mix), "shading: removing a node removes its links");
}

// Points repeated: in flat sketches, in 3D ones, and as features, with every way of spacing them.
static void pointRepeatTests() {
    std::puts("[Q] Repeated points");
    using P3 = std::array<double, 3>;
    const double kPi = std::acos(-1.0);
    auto text = [](const std::vector<P3>& all) { std::string t; for (const P3& p : all) { char b[96]; std::snprintf(b, sizeof b, " (%.6g %.6g %.6g)", p[0], p[1], p[2]); t += b; } return t.empty() ? std::string(" none") : t; };
    auto same = [&](const std::vector<P3>& got, const std::vector<P3>& want, const std::string& what) {
        bool ok = got.size() == want.size();
        for (size_t k = 0; ok && k < got.size(); ++k) ok = std::hypot(got[k][0] - want[k][0], got[k][1] - want[k][1], got[k][2] - want[k][2]) < 1e-7;
        check(ok, what + ": wanted" + text(want) + ", got" + text(got));
    };
    auto copies = [](const Sketch& s) { std::vector<P3> out; if (!s.patterns.empty()) for (int id : s.patterns[0].points) if (const SkPoint* q = findPoint(s, id)) out.push_back({q->x, q->y, q->z}); return out; };
    auto again = [&](Sketch& s) { check(solveSketch(s).ok, "the sketch solves"); return copies(s); };
    auto kept = [&](const Sketch& s, const std::vector<P3>& want, const std::string& what) { // saved, loaded and solved again
        Part p, back; std::string err;
        p.sketches = {s};
        check(parseProject(serializeProject(p), back, &err) && back.sketches.size() == 1 && serializeProject(back) == serializeProject(p), what + ", saved: " + err);
        if (back.sketches.size() == 1) same(again(back.sketches[0]), want, what + ", loaded");
    };
    auto make2 = [&](Sketch& s, int item, SkPattern p, const std::string& what) { std::string why; p.fromSource = true; p.circular = p.kind == kSkCircular; check(skAddPatternOf(s, {item}, p, &why) != 0, what + " is made: " + why); };
    { // Flat, in a row: every way of spacing, along a line from its start.
        Sketch s; s.id = "sketch1";
        const int line = skAddLine(s, skAddPoint(s, 0, 0), skAddPoint(s, 12, 0)), dot = skAddPoint(s, 0, 0);
        SkPattern p; p.kind = kSkLinear; p.dir = line; p.count = 4; p.spacing = 2;
        make2(s, dot, p, "flat row of points");
        same(copies(s), {{2, 0, 0}, {4, 0, 0}, {6, 0, 0}}, "flat point, at a spacing");
        SkPattern& k = s.patterns[0];
        k.step = kStepEven;
        same(again(s), {{4, 0, 0}, {8, 0, 0}, {12, 0, 0}}, "flat point, evenly to the line's end");
        kept(s, {{4, 0, 0}, {8, 0, 0}, {12, 0, 0}}, "flat point, evenly");
        s.patterns[0].step = kStepPercent; s.patterns[0].spacing = 25;
        same(again(s), {{3, 0, 0}, {6, 0, 0}, {9, 0, 0}}, "flat point, 25% of the line apart");
        s.patterns[0].step = kStepTotal; s.patterns[0].spacing = 6;
        same(again(s), {{2, 0, 0}, {4, 0, 0}, {6, 0, 0}}, "flat point, over a total of 6");
        for (SkPoint& q : s.points) if (q.id == findEntity(s, line)->p1) q.x = 24;
        s.patterns[0].step = kStepEven;
        same(again(s), {{8, 0, 0}, {16, 0, 0}, {24, 0, 0}}, "flat point, evenly: a longer line spreads them");
        skBakePatternStep(s, s.patterns[0], false);
        check(s.patterns[0].step == kStepSpacing && std::abs(s.patterns[0].spacing - 8) < 1e-9, "an even spread becomes the spacing it gives, got " + std::to_string(s.patterns[0].spacing));
    }
    { // Flat, along curves: a point in the middle of a line stays on it, and a circle is shared all the way round.
        Sketch s; s.id = "sketch1";
        const int line = skAddLine(s, skAddPoint(s, 0, 0), skAddPoint(s, 12, 0)), dot = skAddPoint(s, 3, 0);
        SkPattern p; p.kind = kSkCurve; p.dir = line; p.count = 4;
        make2(s, dot, p, "points along a line");
        same(copies(s), {{6, 0, 0}, {9, 0, 0}, {12, 0, 0}}, "a point in mid-line runs on from where it is");
        s.patterns[0].equal = false; s.patterns[0].step = kStepPercent; s.patterns[0].spacing = 10;
        same(again(s), {{4.2, 0, 0}, {5.4, 0, 0}, {6.6, 0, 0}}, "along a line, 10% of it apart");
        s.patterns[0].step = kStepTotal; s.patterns[0].spacing = 6;
        same(again(s), {{5, 0, 0}, {7, 0, 0}, {9, 0, 0}}, "along a line, over a total of 6");
        kept(s, {{5, 0, 0}, {7, 0, 0}, {9, 0, 0}}, "along a line, over a total");
        s.patterns[0].step = kStepSpacing; s.patterns[0].spacing = 4;
        same(again(s), {{7, 0, 0}, {11, 0, 0}}, "along a line, only those that fit");
        check(!s.patterns[0].problem.empty(), "and it says that some didn't fit");
        s.patterns[0].fromSource = false; s.patterns[0].equal = true; s.patterns[0].count = 3;
        same(again(s), {{9, 0, 0}, {15, 0, 0}}, "a pattern from an older file keeps its layout");
        Sketch r; r.id = "sketch1";
        const int circle = skAddCircle(r, skAddPoint(r, 0, 0), 5), top = skAddPoint(r, 0, 5);
        SkPattern q; q.kind = kSkCurve; q.dir = circle; q.count = 4;
        make2(r, top, q, "points round a circle");
        same(copies(r), {{-5, 0, 0}, {0, -5, 0}, {5, 0, 0}}, "a point on a circle, four round it from where it is");
    }
    { // In space, through the solver.
        Sketch s; s.id = "sketch1"; s.space = true;
        const int line = skAddLine(s, skAddPoint(s, 0, 0, 0), skAddPoint(s, 0, 3, 4)), dot = skAddPoint(s, 0, 0, 0);
        SkPattern p; p.kind = kSkLinear; p.axis = 2; p.count = 3; p.spacing = 2;
        make2(s, dot, p, "3D row of points");
        same(copies(s), {{0, 0, 2}, {0, 0, 4}}, "3D point along Z");
        s.patterns[0].dir = line; s.patterns[0].step = kStepEven;
        same(again(s), {{0, 1.5, 2}, {0, 3, 4}}, "3D point evenly along a line");
        kept(s, {{0, 1.5, 2}, {0, 3, 4}}, "3D point evenly along a line");
        s.patterns[0].step = kStepPercent; s.patterns[0].spacing = 20;
        same(again(s), {{0, 0.6, 0.8}, {0, 1.2, 1.6}}, "3D point, 20% of the line apart");
        s.patterns[0].step = kStepSpacing; s.patterns[0].spacing = 5; s.patterns[0].count = 2; s.patterns[0].two = true; s.patterns[0].count2 = 2; s.patterns[0].spacing2 = 1; s.patterns[0].axis2 = 0;
        same(again(s), {{0, 3, 4}, {1, 0, 0}, {1, 3, 4}}, "3D grid of points, along a line and X");
        Sketch c; c.id = "sketch1"; c.space = true;
        const int about = skAddLine(c, skAddPoint(c, 0, 0, 0), skAddPoint(c, 6, 0, 0)), one = skAddPoint(c, 2, 0, 3);
        SkPattern t; t.kind = kSkCircular; t.dir = about; t.count = 4; t.angle = 360;
        make2(c, one, t, "3D points round a line");
        same(copies(c), {{2, -3, 0}, {2, 0, -3}, {2, 3, 0}}, "3D point round a line");
        c.patterns[0].dir = findEntity(c, about)->p0; c.patterns[0].axis = 2;
        same(again(c), {{0, 2, 3}, {-2, 0, 3}, {0, -2, 3}}, "3D point round Z through a point");
        kept(c, {{0, 2, 3}, {-2, 0, 3}, {0, -2, 3}}, "3D point round Z through a point");
        Sketch b; b.id = "sketch1"; b.space = true; // up, then across: 3 and 4 long
        const int c0 = skAddPoint(b, 0, 0, 0), c1 = skAddPoint(b, 0, 0, 3), c2 = skAddPoint(b, 4, 0, 3), up = skAddLine(b, c0, c1);
        skAddLine(b, c1, c2);
        const int start = skAddPoint(b, 0, 0, 0);
        SkPattern v; v.kind = kSkCurve; v.dir = up; v.count = 8;
        make2(b, start, v, "3D points along lines");
        same(copies(b), {{0, 0, 1}, {0, 0, 2}, {0, 0, 3}, {1, 0, 3}, {2, 0, 3}, {3, 0, 3}, {4, 0, 3}}, "3D point along two joined lines");
    }
    auto edge = [](const std::string& key) { PlaneRef r; r.type = PlaneRef::Edge; r.key = key; return r; };
    auto at = [](const Out& o, const std::string& owner) { std::vector<P3> out; for (const RefPoint& p : o.b.points) if (isPointOf(p.id, owner)) out.push_back({p.at[0], p.at[1], p.at[2]}); return out; };
    auto warned = [](const Out& o, const std::string& id) { for (const Issue& i : o.b.issues) if (i.msg.rfind(id + ":", 0) == 0) return true; return false; };
    auto rail = [&](const std::string& id, double x1) { Sketch s; s.id = id; s.plane = 0; skAddLine(s, skAddPoint(s, 0, 0), skAddPoint(s, x1, 0)); return s; };
    { // A point feature along a sketch's line, with no body at all.
        Part p; p.sketches.push_back(rail("sketch1", 12));
        p.variables.push_back({"n", "3"});
        Feature f; f.id = "point1"; f.kind = Kind::Point; f.alongCurve = true; f.path = "sketch1"; f.a = 4; f.spread = kStepEven;
        p.features.push_back(f);
        auto are = [&](const std::vector<P3>& want, const std::string& what) { Out o = make(p); check(o.b.ok, what + " builds: " + o.b.error); same(at(o, "point1"), want, what); return o; };
        Feature& k = p.features[0];
        Out o = are({{0, 0, 0}, {4, 0, 0}, {8, 0, 0}, {12, 0, 0}}, "points along a line, evenly");
        check(o.b.points.size() == 4 && o.b.points[0].id == "point1" && o.b.points[3].id == "point1/4", "the first is the feature, the others are numbered");
        k.exprs["count"] = "n";
        are({{0, 0, 0}, {6, 0, 0}, {12, 0, 0}}, "their count from a variable");
        k.withEnds = false;
        are({{3, 0, 0}, {6, 0, 0}, {9, 0, 0}}, "evenly inside its ends");
        k.withEnds = true; k.spread = kStepSpacing; k.b = 2; k.fromDistance = 1;
        are({{1, 0, 0}, {3, 0, 0}, {5, 0, 0}}, "2 apart from 1");
        k.flipNormal = true;
        are({{11, 0, 0}, {9, 0, 0}, {7, 0, 0}}, "from the line's other end");
        k.flipNormal = false; k.spread = kStepPercent; k.b = 25; k.fromDistance = 50;
        are({{6, 0, 0}, {9, 0, 0}, {12, 0, 0}}, "25% apart from halfway");
        k.spread = kStepTotal; k.b = 5; k.fromDistance = 2; k.z = 1;
        are({{2, 0, 1}, {4.5, 0, 1}, {7, 0, 1}}, "over a total of 5, moved up");
        Part back; std::string err;
        check(parseProject(serializeProject(p), back, &err) && serializeProject(back) == serializeProject(p), "points along a curve save and load: " + err);
        same(at(make(back), "point1"), {{2, 0, 1}, {4.5, 0, 1}, {7, 0, 1}}, "and come back where they were");
        k.spread = kStepSpacing; k.b = 5; k.z = 0;
        check(warned(are({{2, 0, 0}, {7, 0, 0}, {12, 0, 0}}, "the last just fits"), "point1") == false, "nothing to warn about");
        k.b = 6;
        check(warned(are({{2, 0, 0}, {8, 0, 0}}, "those that fit"), "point1"), "and it warns about the rest");
        k.path.clear();
        check(warned(are({}, "no curve, no points"), "point1"), "without a curve it only warns");
    }
    { // Along a solid's edges: an upright one, and a round one shared all the way round.
        Part p;
        prim(p, "box1", Shape::Block, Op::Base, 0, 0, 0, 2, 4, 6);
        Feature f; f.id = "point1"; f.kind = Kind::Point; f.alongCurve = true; f.a = 3; f.spread = kStepEven;
        f.planeRefs = {edge(edgeKey(face(p, "box1", "front"), face(p, "box1", "right")))};
        p.features.push_back(f);
        std::vector<P3> got = at(make(p), "point1");
        check(got.size() == 3 && std::abs(std::abs(got[2][2] - got[0][2]) - 6) < 1e-7 && std::abs(got[1][2] - (got[0][2] + got[2][2]) / 2) < 1e-7 && std::hypot(got[0][0] - got[2][0], got[0][1] - got[2][1]) < 1e-7, "three points up a box's edge, got" + text(got));
        StackOptions bare; bare.cone = false;
        Part q = stack(bare);
        f.planeRefs = {edge(edgeKey(face(q, "cylinder1", "wall"), face(q, "cylinder1", "top")))}; f.a = 4;
        q.features.push_back(f);
        got = at(make(q), "point1");
        check(got.size() == 4 && std::abs(std::hypot(got[0][0] - got[2][0], got[0][1] - got[2][1]) - std::sqrt(2.0) * std::hypot(got[0][0] - got[1][0], got[0][1] - got[1][1])) < 1e-6, "four points round a rim, a quarter apart, got" + text(got));
    }
    auto dotAt = [](double x, double y, double z) { Feature f; f.id = "point1"; f.kind = Kind::Point; f.x = x; f.y = y; f.z = z; return f; };
    auto repeat = [](Kind kind, const std::string& id) { Feature f; f.id = id; f.kind = kind; f.op = Op::Union; f.patternTargets = {"point1"}; return f; };
    { // Point features repeated with nothing else in the part, by every pattern, then the copies used.
        auto are = [&](Part p, const Feature& f, const std::vector<P3>& want, const std::string& what) {
            p.features.push_back(f);
            Out o = make(p);
            check(o.b.ok, what + " builds: " + o.b.error);
            same(at(o, f.id), want, what);
            Part back; std::string err;
            check(parseProject(serializeProject(p), back, &err) && serializeProject(back) == serializeProject(p), what + ", saved: " + err);
            return o;
        };
        Part p; p.features.push_back(dotAt(1, 0, 0));
        p.sketches.push_back(rail("sketch1", 13));
        const std::string line = kSketchCurvePrefix + std::string("sketch1|") + std::to_string(p.sketches[0].entities[0].id);
        Feature f = repeat(Kind::LinearPattern, "linear1"); f.a = 3; f.b = 2; f.axis = 0;
        const Out row = are(p, f, {{3, 0, 0}, {5, 0, 0}}, "a point feature in a row");
        check(row.b.points.size() == 3 && row.b.points[2].id == "linear1/2/point1", "its copies are named by the pattern");
        f.patternSkip = {1};
        are(p, f, {{5, 0, 0}}, "one of them left out");
        f.patternSkip.clear(); f.patternTwo = true; f.count2 = 2; f.spacing2 = 4; f.axis2 = 1; f.a = 2;
        are(p, f, {{3, 0, 0}, {1, 4, 0}, {3, 4, 0}}, "a grid of point features");
        f.patternTwo = false; f.a = 4; f.planeRefs = {edge(line)}; f.spread = kStepEven;
        are(p, f, {{5, 0, 0}, {9, 0, 0}, {13, 0, 0}}, "a point feature evenly to a line's end");
        f.spread = kStepPercent; f.b = 10; f.a = 3;
        check(std::abs(are(p, f, {{2.3, 0, 0}, {3.6, 0, 0}}, "a point feature, 10% of a line apart").b.patterns["linear1"].length - 13) < 1e-9, "the line's length is told");
        f.spread = kStepTotal; f.b = 6;
        check(std::abs(are(p, f, {{4, 0, 0}, {7, 0, 0}}, "a point feature over a total of 6").b.patterns["linear1"].length - 13) < 1e-9, "the line's length is told for a plain distance too");
        f = repeat(Kind::LinearPattern, "linear1"); f.a = 3; f.spread = kStepEven;
        check(warned(are(p, f, {}, "evenly along X alone has no end"), "linear1"), "and says to choose a line");
        f = repeat(Kind::CircularPattern, "circular1"); f.a = 4; f.b = 360; f.axis = 2;
        are(p, f, {{0, 1, 0}, {-1, 0, 0}, {0, -1, 0}}, "a point feature round Z");
        f = repeat(Kind::CurvePattern, "curve1"); f.path = "sketch1"; f.a = 4; f.patternEqual = true;
        are(p, f, {{5, 0, 0}, {9, 0, 0}, {13, 0, 0}}, "a point feature along a line, on from where it is");
        f.patternEqual = false; f.spread = kStepTotal; f.b = 6;
        are(p, f, {{3, 0, 0}, {5, 0, 0}, {7, 0, 0}}, "a point feature along a line, over a total of 6");
        f = repeat(Kind::Mirror, "mirror1"); { PlaneRef r; r.type = PlaneRef::Plane; r.key = "2"; f.planeRefs = {r}; }
        are(p, f, {{-1, 0, 0}}, "a point feature mirrored");
        // Points along a curve, repeated as one; an axis through a copy; a pattern of a pattern.
        Part q; q.sketches.push_back(rail("sketch1", 4));
        Feature many = dotAt(0, 0, 0); many.alongCurve = true; many.path = "sketch1"; many.a = 2; many.spread = kStepEven;
        q.features.push_back(many);
        f = repeat(Kind::LinearPattern, "linear1"); f.a = 2; f.b = 3; f.axis = 1;
        are(q, f, {{0, 3, 0}, {4, 3, 0}}, "all the points of a feature repeated");
        q.features.push_back(f);
        Feature up = repeat(Kind::LinearPattern, "linear2"); up.patternTargets = {"linear1"}; up.a = 2; up.b = 5; up.axis = 2;
        are(q, up, {{0, 3, 5}, {4, 3, 5}}, "a pattern of points repeated");
        Feature middle; middle.id = "point2"; middle.kind = Kind::Point;
        for (const char* key : {"refpoint|point1", "refpoint|linear1/1/point1/2"}) { PlaneRef r; r.type = PlaneRef::Point; r.key = key; middle.planeRefs.push_back(r); }
        are(q, middle, {{2, 1.5, 0}}, "a copy used as a reference");
    }
    { // Some of each, to open in the app.
        Part p; p.sketches.push_back(rail("sketch1", 12));
        Sketch& s = p.sketches[0];
        SkPattern k; k.kind = kSkLinear; k.dir = s.entities[0].id; k.count = 4; k.step = kStepPercent; k.spacing = 20;
        make2(s, skAddPoint(s, 0, 2), k, "a flat row to look at");
        Sketch t; t.id = "sketch2"; t.space = true;
        SkPattern c; c.kind = kSkCurve; c.dir = skAddLine(t, skAddPoint(t, 0, 0, 0), skAddPoint(t, 0, 3, 4)); c.count = 5;
        make2(t, skAddPoint(t, 0, 0, 0), c, "a 3D row to look at");
        p.sketches.push_back(t);
        prim(p, "box1", Shape::Block, Op::Base, 0, 0, 0, 2, 4, 6);
        Feature f = dotAt(0, 0, 0); f.alongCurve = true; f.a = 5; f.spread = kStepPercent; f.b = 20; f.fromDistance = 10;
        f.planeRefs = {edge(edgeKey(face(p, "box1", "front"), face(p, "box1", "right")))};
        p.features.push_back(f);
        f = repeat(Kind::LinearPattern, "linear1"); f.a = 4; f.b = 6; f.spread = kStepTotal;
        p.features.push_back(f);
        const Out o = make(p);
        check(o.b.ok && at(o, "point1").size() == 5 && at(o, "linear1").size() == 15, "five points up an edge, repeated three times, got " + std::to_string(at(o, "linear1").size()));
        std::ofstream("build/repeated_points.anv", std::ios::binary) << serializeProject(p);
    }
    { // Beside a solid: the point goes with the feature repeated, and alone it leaves the solid as it was.
        Part p;
        prim(p, "cube1", Shape::Block, Op::Base, 0, 0, 0, 10, 2, 1);
        prim(p, "cylinder1", Shape::Cylinder, Op::Cut, -3, 0, -1, 0.5, 3);
        p.features.push_back(dotAt(-3, 0, 1));
        const double before = make(p).c.volume;
        Feature f = repeat(Kind::LinearPattern, "linear1"); f.a = 3; f.b = 3; f.axis = 0;
        p.features.push_back(f);
        Out o = make(p);
        healthy(o, "points repeated beside a solid");
        same(at(o, "linear1"), {{0, 0, 1}, {3, 0, 1}}, "points repeated beside a solid");
        check(std::abs(o.c.volume - before) < 1e-9 * before, "and the solid is as it was");
        p.features.back().patternTargets = {"cylinder1", "point1"};
        o = make(p);
        healthy(o, "a hole and its point repeated");
        same(at(o, "linear1"), {{0, 0, 1}, {3, 0, 1}}, "a hole and its point repeated together");
        check(o.c.volume < before - 1, "and the holes are cut too, " + std::to_string(before) + " to " + std::to_string(o.c.volume));
        // Through the cache, changed and changed back.
        RebuildCache cache;
        auto last = [&](double b) { p.features.back().b = b; const Build k = rebuild(p, &cache); double x = 0; for (const RefPoint& r : k.points) x = std::max(x, r.at[0]); return x; };
        const double a = last(3), b = last(2), c = last(3);
        check(std::abs(a - 3) < 1e-9 && std::abs(b - 1) < 1e-9 && std::abs(c - 3) < 1e-9, "repeated points follow through the cache, got " + std::to_string(a) + " " + std::to_string(b) + " " + std::to_string(c));
    }
}
// Measurements: read off the part at their step, used by formulas after them, never a build behind.
static void measureTests() {
    std::puts("[M] Measurements");
    auto ref = [](PlaneRef::Type type, const std::string& key) { PlaneRef r; r.type = type; r.key = key; return r; };
    auto measure = [](Part& p, const std::string& id, int what, std::vector<PlaneRef> refs) { Feature f; f.id = id; f.kind = Kind::Measure; f.measure = what; f.planeRefs = std::move(refs); p.features.push_back(f); };
    auto got = [](const Build& b, const std::string& id) { auto it = b.measured.values.find(id); return it == b.measured.values.end() ? std::nan("") : it->second; };
    auto is = [&](const Build& b, const std::string& id, double want, const std::string& what) {
        const auto lost = b.measured.missing.find(id);
        check(std::abs(got(b, id) - want) < 1e-9 * (1 + std::abs(want)), what + " is " + std::to_string(want) + ", got " + std::to_string(got(b, id)) + " " + b.error + (lost == b.measured.missing.end() ? "" : lost->second));
    };
    auto refused = [&](const Build& b, const std::string& id, const std::string& part, const std::string& what) {
        const auto lost = b.measured.missing.find(id);
        check(lost != b.measured.missing.end() && lost->second.find(part) != std::string::npos, what + " has no value, saying \"" + part + "\", got " + (lost == b.measured.missing.end() ? std::to_string(got(b, id)) : lost->second));
    };
    auto saysNo = [&](const Part& p, const std::string& part, const std::string& what) { const Build b = rebuild(p); check(!b.ok && b.error.find(part) != std::string::npos, what + " is refused with \"" + part + "\", got " + (b.ok ? "a build" : b.error)); };
    const double pi = std::acos(-1.0);
    for (double scale : {1.0, 0.001}) { // every kind, in the part's own units
        Part p;
        p.scale = scale;
        addBlock(p, "cube1", Op::Base, 0, 0, 0, 2, 3, 4);
        addCylinderShape(p, "round1", Op::NewBody, 10, 0, 0, 1, 5);
        auto side = [&](const char* role) { return face(p, "cube1", role); };
        const PlaneRef upright = ref(PlaneRef::Edge, edgeKey(side("front"), side("right"))), across = ref(PlaneRef::Edge, edgeKey(side("front"), side("top")));
        const PlaneRef wall = ref(PlaneRef::Face, face(p, "round1", "wall")), itsAxis = ref(PlaneRef::Axis, kRoundAxisPrefix + wall.key);
        measure(p, "measure1", Feature::MeasureLength, {upright, across});
        measure(p, "measure2", Feature::MeasureDistance, {ref(PlaneRef::Face, side("front")), ref(PlaneRef::Face, side("back"))});
        measure(p, "measure3", Feature::MeasureAngle, {ref(PlaneRef::Face, side("front")), ref(PlaneRef::Face, side("right"))});
        measure(p, "measure4", Feature::MeasureArea, {ref(PlaneRef::Face, side("top")), wall});
        measure(p, "measure5", Feature::MeasureVolume, {ref(PlaneRef::Face, side("top"))});
        measure(p, "measure6", Feature::MeasureVolume, {});
        measure(p, "measure7", Feature::MeasureDistance, {ref(PlaneRef::Plane, "0"), ref(PlaneRef::Face, side("top"))});
        measure(p, "measure8", Feature::MeasureDistance, {itsAxis, ref(PlaneRef::Axis, "2")});
        measure(p, "measure9", Feature::MeasureDistance, {itsAxis, upright});
        measure(p, "measure10", Feature::MeasureAngle, {upright, across});
        measure(p, "measure11", Feature::MeasureAngle, {itsAxis, ref(PlaneRef::Plane, "0")});
        measure(p, "measure12", Feature::MeasureLength, {ref(PlaneRef::Edge, edgeKey(wall.key, face(p, "round1", "top")))});
        measure(p, "measure13", Feature::MeasureDistance, {ref(PlaneRef::Face, side("right")), wall});
        measure(p, "measure14", Feature::MeasureDistance, {ref(PlaneRef::Plane, "0"), ref(PlaneRef::Plane, "1")});
        measure(p, "measure15", Feature::MeasureArea, {ref(PlaneRef::Face, "nothere/top")});
        measure(p, "measure16", Feature::MeasureAngle, {upright});
        const Build b = rebuild(p);
        check(b.ok, "a part with measurements builds: " + b.error);
        const std::string at = " at scale " + std::to_string(scale);
        is(b, "measure1", 6, "two edges' length" + at); is(b, "measure2", 3, "two faces' distance" + at); is(b, "measure3", 90, "two faces' angle" + at);
        is(b, "measure4", 6 + 10 * pi, "two faces' area" + at); is(b, "measure5", 24, "a body's volume" + at); is(b, "measure6", 24 + 5 * pi, "the part's volume" + at);
        is(b, "measure7", 4, "a plane to a face" + at); is(b, "measure8", 10, "two axes" + at); is(b, "measure9", std::hypot(9, 1.5), "an axis to an edge" + at);
        is(b, "measure10", 90, "two edges' angle" + at); is(b, "measure11", 90, "an axis to a plane" + at); is(b, "measure12", 2 * pi, "a circle's length" + at);
        is(b, "measure13", 8, "a face to a cylinder" + at);
        refused(b, "measure14", "parallel", "two planes that cross"); refused(b, "measure15", "no longer exists", "a face that's gone"); refused(b, "measure16", "two things", "one pick for an angle");
        Part back; std::string err;
        check(parseProject(serializeProject(p), back, &err) && serializeProject(back) == serializeProject(p) && back.features.back().measure == Feature::MeasureAngle, "measurements save and load: " + err);
    }
    // Used after it, through a variable too, and one measuring what another drives.
    Part p;
    addBlock(p, "cube1", Op::Base, 0, 0, 0, 2, 3, 4);
    measure(p, "measure1", Feature::MeasureLength, {ref(PlaneRef::Edge, edgeKey(face(p, "cube1", "front"), face(p, "cube1", "right")))});
    addBlock(p, "cube2", Op::NewBody, 10, 0, 0, 1, 1, 1).exprs["depth"] = "measure1*2";
    measure(p, "measure2", Feature::MeasureVolume, {ref(PlaneRef::Face, face(p, "cube2", "top"))});
    p.variables = {{"tall", "measure2 + measure1.value"}};
    addBlock(p, "cube3", Op::NewBody, 20, 0, 0, 1, 1, 1).exprs["depth"] = "tall";
    measure(p, "measure3", Feature::MeasureVolume, {ref(PlaneRef::Face, face(p, "cube3", "top"))});
    RebuildCache cache;
    for (double depth : {4.0, 5.0, 5.0, 2.5, 4.0}) { // the same with a cache as without, back to a height already built too
        feat(p, "cube1")->c = depth;
        for (RebuildCache* use : {(RebuildCache*)nullptr, &cache}) {
            const Build b = rebuild(p, use);
            const std::string at = std::string(use ? ", cached" : "") + " at " + std::to_string(depth);
            check(b.ok, "what measurements drive builds" + at + ": " + b.error);
            is(b, "measure1", depth, "the first" + at); is(b, "measure2", 2 * depth, "one driven by the first" + at); is(b, "measure3", 3 * depth, "one driven by both, through a variable" + at);
            std::set<std::string> once;
            bool twice = false;
            for (const auto& [id, ms] : b.featureMs) twice = (id[0] != '(' && !once.insert(id).second) || twice; // not "(sketches)"
            check(!twice, "no feature is built twice" + at);
        }
    }
    feat(p, "cube1")->c = 4;
    { // names
        Part q = p;
        check(exprToDisplay(q, "measure1*2") == "Measure1*2" && exprToStored(q, "Measure1*2") == "measure1*2", "shown by its name: " + exprToDisplay(q, "measure1*2") + ", " + exprToStored(q, "Measure1*2"));
        feat(q, "measure1")->name = "Height";
        check(exprToDisplay(q, "measure1 + 5") == "Height + 5" && exprToStored(q, "Height + 5") == "measure1 + 5", "renamed, its formulas follow: " + exprToDisplay(q, "measure1 + 5"));
        q.variables.push_back({"measure1", "7"});
        feat(q, "cube2")->exprs["depth"] = "measure1";
        is(rebuild(q), "measure2", 7, "a variable of that name wins: the volume");
    }
    { // a sketch's dimension, and a table's cell
        Part q = p;
        Sketch* s = nullptr;
        for (Sketch& each : q.sketches) if (each.id == "cube3_sketch") s = &each;
        const int width = s ? skAddConstraint(*s, ConType::Distance, s->entities[0].p0, s->entities[0].p1, 1) : 0; // the bottom line's ends
        if (s) for (SkConstraint& c : s->constraints) if (c.id == width) c.expr = "measure1";
        check(width != 0, "the block's sketch takes a dimension");
        is(rebuild(q), "measure3", 4 * 12, "a sketch's dimension driven by one: the volume");
        Feature f; f.id = "table1"; f.kind = Kind::TablePattern; f.op = Op::NewBody; f.patternTargets = {"cube3"};
        f.table = {{TableCell{0, "measure1*10"}, TableCell{0}, TableCell{0}, TableCell{0}}};
        Part r = p;
        r.features.push_back(f);
        measure(r, "measure4", Feature::MeasureVolume, {});
        const Build b = rebuild(r);
        const Feature* made = findFeature(b.resolved, "table1");
        check(b.ok && made && made->table[0][0].value == 40, "a table's cell driven by one: " + b.error);
        is(b, "measure4", 24 + 8 + 12 + 12, "the volume with its copy");
    }
    { // what can't be: before it, itself, the scale; and one without a value
        Part q = p; feat(q, "cube1")->exprs["depth"] = "measure1"; saysNo(q, "measured after", "a feature using what's measured after it");
        q = p; feat(q, "cube1")->exprs["depth"] = "tall"; saysNo(q, "measured after", "the same through a variable");
        q = p; q.exprs["scale"] = "measure1"; saysNo(q, "part.scale", "a scale using one");
        q = p; feat(q, "measure1")->suppressed = true; saysNo(q, "suppressed", "one that's suppressed");
        q = p; feat(q, "measure1")->planeRefs[0].key = "gone~gone"; saysNo(q, "no longer exists", "one that lost its edge");
        feat(q, "cube2")->exprs.clear(); q.variables[0].expr = "3";
        Build b = rebuild(q);
        check(b.ok && std::any_of(b.issues.begin(), b.issues.end(), [](const Issue& i) { return i.msg.find("measure1") != std::string::npos; }), "one that lost its edge, unused, only warns: " + b.error);
        q = p; q.rollback = 1;
        b = rebuild(q);
        check(b.ok && b.measured.values.empty(), "rolled back above them, the part builds: " + b.error);
        const std::set<std::string> uses = featureUses(p, *feat(p, "cube3"));
        check(uses.count("measure1") && uses.count("measure2"), "the tree knows a feature needs the measurements its formulas use");
    }
    { // the game's part keeps what the whole part measures
        Part q = p;
        feat(q, "cube1")->bakeOnly = true;
        const Build whole = rebuild(q), game = rebuild(gameMeshPart(whole));
        check(whole.ok && game.ok, "the game's part builds without what's measured: " + whole.error + game.error);
        is(game, "measure3", 12, "the volume in the game's part");
    }
    { // alone in a part
        Part q; measure(q, "measure1", Feature::MeasureVolume, {});
        const Build b = rebuild(q);
        check(b.ok, "a measurement alone builds: " + b.error);
        refused(b, "measure1", "no solid", "an empty part's volume");
    }
}
// Pattern tables as a spreadsheet, and the functions formulas have. No geometry but the last block.
static void tableTests() {
    std::puts("[T] Tables and formulas");
    Part p;
    p.variables = {{"pitch", "20"}, {"B1", "7"}, {"log", "3"}};
    auto is = [&](const std::string& expr, double want) {
        double v = 0; std::string why;
        const bool ok = evaluateInPart(p, expr, v, &why);
        check(ok && std::abs(v - want) < 1e-9, expr + " is " + std::to_string(want) + ", got " + (ok ? std::to_string(v) : why));
    };
    auto fails = [&](const std::string& expr, const std::string& part) {
        double v = 0; std::string why;
        check(!evaluateInPart(p, expr, v, &why) && why.find(part) != std::string::npos, expr + " is refused with \"" + part + "\", got " + why);
    };
    is("if(pitch > 10, 1, 2)", 1); is("IF(pitch<=10; 1; 2)", 2); is("if(0.1+0.2 = 0.3, 5, 6)", 5); is("if(0.1+0.2 > 0.3, 5, 6)", 6);
    is("if(pitch = 0, 1/0, 4)", 4); is("if(1, 4, sqrt(-1) + nothere)", 4); is("if(0, if(1, 1/0, 2), 3)", 3); is("if(0, log(0, 1), 3)", 3);
    is("and(1, pitch <> 3)", 1); is("or(0, 0)", 0); is("not(0)", 1); is("(2 > 1) + 1", 2);
    is("mod(7, 3)", 1); is("mod(-1, 3)", 2); is("mod(0.3, 0.1)", 0); is("log(1000)", 3); is("log(8, 2)", 3); is("ln(exp(2))", 2); is("log + 1", 4);
    is("atan2(1, 1)", 45); is("sign(-3)", -1); is("SUM(1, 2, 3)", 6); is("average(2, 4)", 3); is("count(5, 5)", 2); is("B1 + 1", 8);
    fails("mod(1, 0)", "division by zero"); fails("log(0)", "above 0"); fails("if(1, 2)", "three values"); fails("if(0, wrong(1), 2)", "unknown function");
    fails("$A$1 + 1", "table"); fails("sum(A1:A3)", "table"); fails("1/0", "division by zero");
    Part named = p;
    check(resolveParameters(named, nullptr), "a variable called log still builds");

    auto value = [&](const TableRows& rows, int r, int c) { double v = 0; std::string why; return evaluateCell(p, rows, r, c, v, &why) ? v : std::nan(""); };
    TableRows t = {{TableCell{10}, TableCell{0, "A1+23"}, TableCell{0, "B1+1"}, TableCell{0, "$B$1+1"}}};
    check(value(t, 0, 1) == 33 && value(t, 0, 2) == 8 && value(t, 0, 3) == 34, "a cell by name; a variable of that name wins, $ means the cell");
    std::string why;
    TableRows f = {{TableCell{10}, TableCell{1}}, {TableCell{0, "A1+23"}, TableCell{0, "$A$1*i"}}};
    check(fillTableDown(p, f, 1, 0, 5, &why) && f.size() == 6 && f[5][0].expr == "A5+23" && f[5][0].value == 125 && f[5][1].expr == "$A$1*i" && f[5][1].value == 60,
          "A1+23 filled down past the end: " + f.back()[0].expr + " = " + std::to_string(f.back()[0].value) + " " + why);
    f[0][1] = cellFromText(p, "=sum(A1:A6)");
    check(refreshTable(p, f, &why) && f[0][1].value == 6 * 10 + 23 * 15, "a range over the column, got " + std::to_string(f[0][1].value) + " " + why);
    check(addTableRow(p, f, true, &why) && f[6][0].expr == "A6+23" && f[6][0].value == 148, "a new copy goes on with the column's formula");
    removeTableRow(p, f, 2);
    check(f[2][0].expr == "(56)+23" || f[2][0].expr == "56+23", "a removed row's value is kept by what used it, got " + f[2][0].expr);
    check(f[3][0].expr == "A3+23" && f[3][0].value == 102 && f[0][1].expr == "sum(A1:A5)", "those below follow, the range shrinks: " + f[3][0].expr + ", " + f[0][1].expr);
    TableRows cols = {{TableCell{4}, TableCell{5}, TableCell{0, "A1+$B$1"}}};
    removeTableColumn(p, cols, 0);
    check(cols[0].size() == 2 && cols[0][1].expr == "4+$A$1" && value(cols, 0, 1) == 9, "a removed column, got " + cols[0][1].expr);
    TableRows circle = {{TableCell{0, "A2"}}, {TableCell{0, "A1"}}};
    double v = 0;
    check(!evaluateCell(p, circle, 0, 0, v, &why) && why.find("circular") != std::string::npos, "cells in a circle: " + why);
    check(!evaluateCell(p, {{TableCell{0, "A9"}}}, 0, 0, v, &why) && why.find("no cell A9") != std::string::npos, "a cell that isn't there: " + why);
    TableRows deep = {{TableCell{1}}, {TableCell{0, "A1+1"}}};
    check(fillTableDown(p, deep, 1, 0, 1999, &why) && value(deep, 1999, 0) == 2000, "two thousand rows in a chain " + why);
    TableRows broken = {{TableCell{1}}, {TableCell{0, "1/(A1-1.5)"}}, {TableCell{3}}};
    broken[0][0].value = -0.5; // the second is -0.5 again, so the third is too: fine; then one that divides by zero
    broken[1][0].expr = "1/(A1+1.5)-2.5";
    const TableRows was = broken;
    check(!fillTableDown(p, broken, 1, 0, 2, &why) && broken.size() == was.size() && broken[2][0].expr.empty() && why.find("A3") != std::string::npos, "a fill that would divide by zero changes nothing: " + why);

    for (const auto& [text, want] : std::vector<std::pair<std::string, double>>{{"12,5", 12.5}, {"1 234,5", 1234.5}, {"1\xC2\xA0" "234", 1234}, {"1,234.5", 1234.5}, {"1.234,5", 1234.5}, {"50%", 0.5}, {"-3", -3}, {"= 4", 4}, {"1e3", 1000}, {"\xE2\x88\x92" "2", -2}})
        { const TableCell c = cellFromText(p, text); check(c.expr.empty() && std::abs(c.value - want) < 1e-12, "a cell reads " + text + " as " + std::to_string(want) + ", got " + std::to_string(c.value) + c.expr); }
    check(cellFromText(p, "3-4").expr == "3-4" && cellFromText(p, "=A1*2").expr == "A1*2" && cellFromText(p, "12,5*2").expr == "12.5*2", "formulas stay formulas");
    TableRows g = {{TableCell{1}, TableCell{2}}, {TableCell{3}, TableCell{0, "A2*2"}}};
    check(pasteTable(p, g, 1, 0, "5\r\n6,5\r\n7\r\n", &why) && g.size() == 4 && g[2][0].value == 6.5 && g[3][1].expr == "A4*2" && g[3][1].value == 14, "a column pasted from Excel adds its copies: " + why);
    check(pasteTable(p, g, 0, 0, "1\t=A1+1\r\n\t9", &why) && g[0][1].value == 2 && g[1][0].value == 5 && g[1][1].value == 9, "a block pasted, an empty cell left alone: " + why);
    const size_t rows = g.size();
    check(!pasteTable(p, g, 0, 1, "1\t2", &why) && !pasteTable(p, g, 0, 0, "X\tY\n1\t2", &why) && g.size() == rows && g[0][0].value == 1, "a paste that doesn't fit or read changes nothing: " + why);

    std::string name, expr;
    check(splitFormula("x = if(pitch = 20, 1, 2)", name, expr) && name == "x" && expr == "if(pitch = 20, 1, 2)", "a formula with a comparison in brackets");
    check(splitFormula("pitch >= 3", name, expr) && name.empty() && !splitFormula("x = 1 = 2", name, expr), "a comparison isn't an assignment");
    check(!formulaLatex(p, "x", "if(pitch >= 20, mod(7, 3), log(10))", 0).empty(), "it can be drawn");

    // Renaming a variable leaves cells alone, and a table drives real copies, saved and loaded.
    Part q; prim(q, "cube1", Shape::Block, Op::Base, 0, 0, 0, 10, 2, 1); prim(q, "cylinder1", Shape::Cylinder, Op::Cut, -3, 0, -1, 0.5, 3);
    q.variables = {{"A", "3"}};
    Feature k; k.id = "table1"; k.kind = Kind::TablePattern; k.op = Op::Union; k.patternTargets = {"cylinder1"};
    k.table = {{TableCell{0, "A"}, TableCell{0}, TableCell{0}, TableCell{0}}, {TableCell{0, "$A$1+sum(A1:A1)*0+if(i=2, A, 0)"}, TableCell{0}, TableCell{0}, TableCell{0}}};
    q.features.push_back(k);
    check(renameVariable(q, "A", "gap", &why) && q.features.back().table[1][0].expr == "$A$1+sum(A1:A1)*0+if(i=2, gap, 0)", "renaming A leaves $A$1: " + q.features.back().table[1][0].expr);
    Out o = make(q);
    healthy(o, "a table with cell formulas");
    const double want = 10 * 2 * 1 - 3 * 3.14159265358979 * 0.25;
    check(o.b.ok && std::abs(o.c.volume - want) < 0.02 * want && o.b.resolved.features.back().table[1][0].value == 6, "its copies stand 3 and 6 along, volume " + std::to_string(o.c.volume) + " " + o.b.error);
    Part back;
    const std::string text = serializeProject(q);
    check(parseProject(text, back, &why) && serializeProject(back) == text && back.features.back().table[1][0].expr == q.features.back().table[1][0].expr, "cell formulas survive saving: " + why);
    q.features.back().table[1][0].expr = "A7";
    const Build bad = rebuild(q);
    check(!bad.ok && bad.error.find("cell A2") != std::string::npos && bad.error.find("A7") != std::string::npos, "a build names the cell at fault: " + bad.error);
}
static void morePatternTests() {
    std::puts("[N] More patterns, Insert Part, Move/Copy Body");
    auto plate = []() { Part p; prim(p, "cube1", Shape::Block, Op::Base, 0, 0, 0, 10, 2, 1); prim(p, "cylinder1", Shape::Cylinder, Op::Cut, -3, 0, -1, 0.5, 3); return p; };
    Part linear = plate();
    { Feature row; row.id = "linear1"; row.kind = Kind::LinearPattern; row.op = Op::Union; row.a = 3; row.b = 3; row.axis = 0; row.patternTargets = {"cylinder1"}; linear.features.push_back(row); }
    const Out lo = make(linear);
    healthy(lo, "more patterns: the linear plate");
    const double want = lo.c.volume;
    auto same = [&](const Part& p, const std::string& name) {
        Out o = make(p);
        const int failed = g_fail;
        healthy(o, name);
        check(o.b.ok && std::abs(o.c.volume - want) < 1e-4 * want, name + ": three holes as the linear pattern makes, volume " + std::to_string(o.c.volume) + " vs " + std::to_string(want));
        if (g_fail != failed) dumpPart(p, "pattern");
        return o;
    };
    auto pattern = [](Kind k, const std::string& id) { Feature f; f.id = id; f.kind = k; f.op = Op::Union; f.patternTargets = {"cylinder1"}; return f; };
    auto flatSketch = [](const std::string& id) { Sketch s; s.id = id; s.plane = 0; return s; };
    { // Curve driven: along a sketch line from the hole, three spread over it.
        Part p = plate();
        Sketch path = flatSketch("path1");
        skAddLine(path, skAddPoint(path, -3, 0), skAddPoint(path, 3, 0));
        p.sketches.push_back(path);
        Feature f = pattern(Kind::CurvePattern, "curve1"); f.path = "path1"; f.a = 3; f.patternEqual = true;
        p.features.push_back(f);
        same(p, "curve pattern");
        p.features.back().patternEqual = false; p.features.back().b = 3;
        same(p, "curve pattern at a spacing");
    }
    { // Sketch driven: a copy on each of a sketch's points, the hole going by its own center.
        Part p = plate();
        Sketch pts = flatSketch("points1");
        skAddPoint(pts, 0, 0); skAddPoint(pts, 3, 0);
        p.sketches.push_back(pts);
        Feature f = pattern(Kind::SketchPattern, "sketchpattern1"); f.sketch = "points1";
        p.features.push_back(f);
        same(p, "point pattern by a sketch");
    }
    { // Surface bodies and single faces, by every pattern and a mirror. A 1 x 1 x 2 tube of four walls 3 out along X.
        auto count = [](const TopoDS_Shape& s, TopAbs_ShapeEnum k) { TopTools_IndexedMapOfShape m; if (!s.IsNull()) TopExp::MapShapes(s, k, m); return m.Extent(); };
        auto copiesOf = [](const Out& o, const std::string& id) { int n = 0; for (const FaceRec& r : o.b.faces) n += r.root.rfind(id + "/", 0) == 0; return n; };
        auto tube = [&] {
            Part p; Sketch s = flatSketch("sketch1");
            const int c0 = skAddPoint(s, 3, 0), c1 = skAddPoint(s, 4, 0), c2 = skAddPoint(s, 4, 1), c3 = skAddPoint(s, 3, 1);
            skAddLine(s, c0, c1); skAddLine(s, c1, c2); skAddLine(s, c2, c3); skAddLine(s, c3, c0);
            p.sketches.push_back(s);
            Feature e; e.id = "extrude1"; e.kind = Kind::Extrude; e.op = Op::NewBody; e.surface = true; e.sketch = "sketch1"; e.c = 2;
            p.features.push_back(e);
            return p;
        };
        std::vector<std::string> walls;
        for (const FaceRec& r : make(tube()).b.faces) walls.push_back(r.root);
        check(walls.size() == 4, "the tube has four walls");
        std::vector<std::pair<std::string, Feature>> kinds;
        auto add = [&](Kind k, const std::string& name) -> Feature& { Feature f; f.id = "copy1"; f.kind = k; f.op = Op::Union; kinds.push_back({name, f}); return kinds.back().second; };
        { Feature& f = add(Kind::CircularPattern, "circular"); f.a = 3; f.b = 360; f.axis = 2; }
        { Feature& f = add(Kind::LinearPattern, "linear"); f.a = 3; f.b = 5; f.axis = 1; }
        { Feature& f = add(Kind::TablePattern, "table"); f.table = {{TableCell{0}, TableCell{5}, TableCell{0}, TableCell{0}}, {TableCell{0}, TableCell{10}, TableCell{0}, TableCell{0}}}; }
        { Feature& f = add(Kind::SketchPattern, "point"); for (double y : {5.0, 10.0}) { PlaneRef r; r.type = PlaneRef::Point; r.key = "refpoint|dot" + std::to_string((int)y); f.refs2.push_back(r); } }
        { Feature& f = add(Kind::CurvePattern, "curve"); f.path = "rail1"; f.a = 3; f.patternEqual = true; }
        { Feature& f = add(Kind::FillPattern, "fill"); f.sketch = "bound1"; f.b = 5; f.fillStagger = 90; }
        { Feature& f = add(Kind::Mirror, "mirror"); PlaneRef r; r.type = PlaneRef::Plane; r.key = "2"; f.planeRefs = {r}; }
        for (const auto& [name, f] : kinds) {
            Part base = tube();
            for (double y : {5.0, 10.0}) { Feature d; d.id = "dot" + std::to_string((int)y); d.kind = Kind::Point; d.x = 3.5; d.y = y; d.z = 1; base.features.push_back(d); }
            Sketch rail = flatSketch("rail1"); skAddLine(rail, skAddPoint(rail, 0, 0), skAddPoint(rail, 0, 10)); base.sketches.push_back(rail);
            Sketch bound = flatSketch("bound1");
            const int b0 = skAddPoint(bound, 1, -1), b1 = skAddPoint(bound, 6, -1), b2 = skAddPoint(bound, 6, 12), b3 = skAddPoint(bound, 1, 12);
            skAddLine(bound, b0, b1); skAddLine(bound, b1, b2); skAddLine(bound, b2, b3); skAddLine(bound, b3, b0); base.sketches.push_back(bound);
            const int times = f.kind == Kind::Mirror ? 1 : 2;
            for (const std::string way : {"nothing chosen", "the body", "one face", "two faces that touch", "two faces apart"}) {
                Part p = base;
                Feature k = f;
                int each = 4, shells = 1;
                if (way == "the body") k.patternBodies = {walls[0]};
                else if (way == "one face") { k.patternFaces = {walls[0]}; each = 1; }
                else if (way == "two faces that touch") { k.patternFaces = {walls[0], walls[1]}; each = 2; }
                else if (way == "two faces apart") { k.patternFaces = {walls[0], walls[2]}; each = 2; shells = 2; }
                p.features.push_back(k);
                Out o = make(p);
                const std::string what = name + " pattern of a surface, " + way;
                check(o.b.ok && copiesOf(o, "copy1") == each * times, what + ": " + std::to_string(each * times) + " faces copied, got " + std::to_string(copiesOf(o, "copy1")) + " " + o.b.error);
                check(count(o.b.shape, TopAbs_SHELL) == 1 + shells * times, what + ": bodies, got " + std::to_string(count(o.b.shape, TopAbs_SHELL)));
                Part back; std::string err;
                check(parseProject(serializeProject(p), back, &err) && back.features.back().patternFaces == k.patternFaces && serializeProject(back) == serializeProject(p), what + ", saved: " + err);
            }
        }
        // Faces of a solid: the hole's wall repeats the hole, a boss's faces the boss; without merging, surfaces.
        Part p = plate();
        std::vector<std::string> hole;
        for (const FaceRec& r : make(p).b.faces) if (r.feature == "cylinder1") hole.push_back(r.root);
        Feature row; row.id = "linear1"; row.kind = Kind::LinearPattern; row.op = Op::Union; row.a = 3; row.b = 3; row.axis = 0; row.patternFaces = hole;
        p.features.push_back(row);
        same(p, "linear pattern of a hole's faces");
        p.features.back().op = Op::NewBody;
        Out o = make(p);
        check(o.b.ok && count(o.b.shape, TopAbs_SOLID) == 1 && copiesOf(o, "linear1") == 2 * (int)hole.size(), "a hole's wall without merging: surfaces, got " + std::to_string(copiesOf(o, "linear1")) + " " + o.b.error);
        Part q; prim(q, "cube1", Shape::Block, Op::Base, 0, 0, 0, 10, 2, 1); prim(q, "cube2", Shape::Block, Op::Union, -3, 0, 1, 1, 1, 1);
        row.patternFaces.clear();
        for (const FaceRec& r : make(q).b.faces) if (r.feature == "cube2") row.patternFaces.push_back(r.root);
        q.features.push_back(row);
        o = make(q);
        healthy(o, "linear pattern of a boss's faces");
        check(std::abs(o.c.volume - 23) < 1e-3, "a boss by its faces, three times: volume 23, got " + std::to_string(o.c.volume));
        row.patternFaces = {row.patternFaces[0]};
        q.features.back() = row;
        o = make(q);
        check(o.b.ok, "a single face of a boss builds: " + o.b.error);
        row.patternFaces = {"gone/top"};
        q.features.back() = row;
        o = make(q);
        check(o.b.ok && std::any_of(o.b.issues.begin(), o.b.issues.end(), [](const Issue& i) { return i.msg.find("gone/top") != std::string::npos; }), "a face that's gone is told: " + o.b.error);
    }
    { // Point driven by the ends of a sketch's lines: always, but construction ones only when asked.
        Part p = plate();
        Sketch pts = flatSketch("points1");
        skAddLine(pts, skAddPoint(pts, 0, 0), skAddPoint(pts, 3, 0));
        p.sketches.push_back(pts);
        Feature f = pattern(Kind::SketchPattern, "pointpattern1"); f.sketch = "points1";
        p.features.push_back(f);
        same(p, "point pattern by a line's ends");
        p.features.back().constructionPoints = 2;
        const std::string text = serializeProject(p);
        Part back; std::string err;
        check(text.find("patternpoints") == std::string::npos && parseProject(text, back, &err) && back.features.back().constructionPoints == 2 && make(back).b.patterns["pointpattern1"].spots.empty(),
              "a file from before keeps to lone points and circle centers " + err);
        p.features.back().constructionPoints = 0;
        p.sketches.back().entities[0].construction = true;
        { Out o = make(p); check(o.b.ok && o.b.patterns["pointpattern1"].spots.empty(), "a construction line's ends are ignored"); }
        p.features.back().constructionPoints = 1;
        same(p, "point pattern by a construction line's ends");
        check(parseProject(serializeProject(p), back, &err) && serializeProject(back) == serializeProject(p), "point pattern's choice saved: " + err);
        same(back, "point pattern by a construction line's ends, loaded");
        p.features.back().constructionPoints = 0; // the line still ignored, what sits on its ends used
        skAddCircle(p.sketches.back(), p.sketches.back().entities[0].p1, 0.2); skAddPoint(p.sketches.back(), 0, 0);
        same(p, "point pattern by a circle and a point on a construction line's ends");
    }
    { // Point driven by point features: one by one, several made by one feature, with a sketch too, and by a corner.
        auto dot = [](const std::string& id, double x) { Feature f; f.id = id; f.kind = Kind::Point; f.x = x; f.y = 0; f.z = 0.5; return f; };
        auto to = [](const std::string& key) { PlaneRef r; r.type = PlaneRef::Point; r.key = key; return r; };
        Part p = plate();
        p.features.push_back(dot("point1", 0)); p.features.push_back(dot("point2", 3));
        Feature f = pattern(Kind::SketchPattern, "pointpattern1"); f.refs2 = {to("refpoint|point1"), to("refpoint|point2")};
        p.features.push_back(f);
        same(p, "point pattern by two point features");
        Part back; std::string err;
        check(parseProject(serializeProject(p), back, &err) && serializeProject(back) == serializeProject(p), "point pattern saved: " + err);
        same(back, "point pattern loaded");
        check(featureUses(p, p.features.back()) == std::set<std::string>{"cylinder1", "point1", "point2"}, "point pattern uses its points");
        p.features.back().refs2.push_back(to("refpoint|point1"));
        Sketch pts = flatSketch("points1"); skAddPoint(pts, 3, 0);
        p.sketches.push_back(pts);
        p.features.back().sketch = "points1"; p.features.back().refs2.erase(p.features.back().refs2.begin() + 1);
        Out o = same(p, "point pattern by a sketch and a point feature given twice");
        check(o.b.patterns["pointpattern1"].spots.size() == 2, "a point given twice gets one copy");
        p.features.back().sketch.clear();
        p.features.back().refs2 = {to("refpoint|point1"), to("refpoint|point2"), to("refpoint|gone")};
        o = same(p, "point pattern with a point gone");
        check(std::any_of(o.b.issues.begin(), o.b.issues.end(), [](const Issue& i) { return i.msg.find("isn't there anymore") != std::string::npos; }), "a point that's gone is told");
        Part q = plate(); // one feature making two points, 3 apart along a line
        Sketch rail = flatSketch("rail1"); skAddLine(rail, skAddPoint(rail, 0, 0), skAddPoint(rail, 3, 0));
        q.sketches.push_back(rail);
        Feature many = dot("point1", 0); many.alongCurve = true; many.path = "rail1"; many.a = 2; many.spread = kStepEven; many.withEnds = true;
        q.features.push_back(many);
        f.refs2 = {to("refpoint|point1")};
        q.features.push_back(f);
        same(q, "point pattern by all the points of one feature");
    }
    { // Fill: the plate's outline drawn in a sketch, filled 3 apart in square rows kept 0.9 from its sides.
        Part p = plate();
        Sketch b = flatSketch("bound1");
        const int c0 = skAddPoint(b, -5, -1), c1 = skAddPoint(b, 5, -1), c2 = skAddPoint(b, 5, 1), c3 = skAddPoint(b, -5, 1);
        skAddLine(b, c0, c1); skAddLine(b, c1, c2); skAddLine(b, c2, c3); skAddLine(b, c3, c0);
        p.sketches.push_back(b);
        Feature f = pattern(Kind::FillPattern, "fill1"); f.sketch = "bound1"; f.b = 3; f.fillStagger = 90; f.fillMargin = 0.9;
        p.features.push_back(f);
        same(p, "fill pattern");
    }
    { // Two directions, reversed, with one skipped; names kept when a count changes; saved and loaded.
        Part p = plate();
        Feature f = pattern(Kind::LinearPattern, "linear1"); f.a = 2; f.b = 6; f.axis = 0; f.patternTwo = true; f.count2 = 2; f.spacing2 = 3; f.axis2 = 0;
        p.features.push_back(f); // 6 and 3 along X: holes at 3, 0 and 6, the last off the plate
        p.features.back().patternSkip = {1001};
        Out o = same(p, "grid pattern with one skipped");
        check(o.b.patterns.count("linear1") && o.b.patterns["linear1"].spots.size() == 3, "grid pattern: it tells where each copy is, skipped ones too");
        check(o.b.copyMoves.count("linear1/1") && o.b.copyMoves.count("linear1/1000") && o.b.copyMoves.size() == 2, "grid pattern: copies numbered by their place");
        Part back; std::string err;
        check(parseProject(serializeProject(p), back, &err), err);
        same(back, "grid pattern saved and loaded");
        p.features.back() = pattern(Kind::LinearPattern, "linear1");
        p.features.back().a = 3; p.features.back().b = -3; p.features.back().axis = 0; p.features.back().flipNormal = true;
        same(p, "linear pattern reversed");
    }
    { // Along lines of two sketches, as one path.
        Part p = plate();
        Sketch one = flatSketch("path1"), two = flatSketch("path2");
        const int l1 = skAddLine(one, skAddPoint(one, -3, 0), skAddPoint(one, -1, 0)), l2 = skAddLine(two, skAddPoint(two, 3, 0), skAddPoint(two, -1, 0));
        p.sketches.push_back(two);
        p.sketches.push_back(one);
        Feature f = pattern(Kind::CurvePattern, "curve1"); f.a = 3; f.patternEqual = true;
        for (auto [id, line] : {std::pair<std::string, int>{"path1", l1}, {"path2", l2}}) { PlaneRef r; r.type = PlaneRef::Edge; r.key = kSketchCurvePrefix + id + "|" + std::to_string(line); f.planeRefs.push_back(r); }
        p.features.push_back(f);
        Out o = same(p, "curve pattern along lines of two sketches");
        check(std::abs(o.b.patterns["curve1"].length - 6) < 1e-9, "curve pattern: its path's whole length, got " + std::to_string(o.b.patterns["curve1"].length));
        SkConstraint path; path.id = p.sketches.back().nextId++; path.type = ConType::PathLength; path.path = {l1}; path.a = l1; path.driven = true;
        p.sketches.back().constraints.push_back(path);
        p.features.back().planeRefs[0].key = std::string(kSketchCurvePrefix) + "path1|" + std::to_string(path.id);
        same(p, "curve pattern along a sketch's path and a line");
    }
    { // Circular: 120 between copies is the same as three all the way round, whichever way it turns.
        Part p; prim(p, "cube1", Shape::Block, Op::Base, 0, 0, 0, 10, 10, 1); prim(p, "cylinder1", Shape::Cylinder, Op::Cut, 3, 0, -1, 0.5, 3);
        Feature f = pattern(Kind::CircularPattern, "circular1"); f.a = 3; f.b = 360; f.axis = 2;
        p.features.push_back(f);
        const double full = make(p).c.volume;
        p.features.back().patternEach = true; p.features.back().b = 120; p.features.back().flipNormal = true;
        Out o = make(p);
        healthy(o, "circular pattern by angle between");
        check(std::abs(o.c.volume - full) < 1e-6 * full, "circular pattern: 120 each is a third of the way round");
    }
    { // Table: a row per copy.
        Part p = plate();
        Feature f = pattern(Kind::TablePattern, "table1");
        f.table = {{TableCell{3}, TableCell{0}, TableCell{0}, TableCell{0}}, {TableCell{0, "i*3"}, TableCell{0}, TableCell{0}, TableCell{0}}};
        p.features.push_back(f);
        same(p, "table pattern");
        std::string err;
        const std::string text = serializeProject(p);
        Part back;
        check(parseProject(text, back, &err) && serializeProject(back) == text && back.features.back().table.size() == 2 && back.features.back().table[1][0].expr == "i*3",
              "table pattern: survives saving: " + err);
    }
    { // Variable: the hole drawn with a dimension from the origin; each copy is the part rebuilt with its row's value.
        Part p; prim(p, "cube1", Shape::Block, Op::Base, 0, 0, 0, 10, 2, 1);
        Sketch s = flatSketch("holes1"); s.offset = -1;
        const int o = skAddPoint(s, 0, 0);
        skAddConstraint(s, ConType::Fix, o, 0, 0, 0);
        const int c = skAddPoint(s, -3, 0);
        const int dx = skAddConstraint(s, ConType::HDistance, o, c, -3);
        skAddConstraint(s, ConType::VDistance, o, c, 0);
        skAddConstraint(s, ConType::Radius, skAddCircle(s, c, 0.5), 0, 0.5);
        p.sketches.push_back(s);
        Feature hole; hole.id = "hole1"; hole.kind = Kind::Extrude; hole.op = Op::Cut; hole.sketch = "holes1"; hole.c = 3;
        p.features.push_back(hole);
        Feature f = pattern(Kind::VariablePattern, "variable1"); f.patternTargets = {"hole1"};
        f.tableColumns = {"holes1.d" + std::to_string(dx)};
        f.table = {{TableCell{0}}, {TableCell{3}}};
        p.features.push_back(f);
        Out o1 = same(p, "variable pattern");
        p.features.back().table[1][0] = TableCell{3.5};
        Out o2 = make(p);
        check(o2.b.ok && std::abs(o2.c.volume - want) < 1e-4 * want, "variable pattern: a row's new value moves its copy, same volume: " + o2.b.error);
        p.features.back().tableColumns = {"holes1.nothing"};
        Build bad = rebuild(p);
        check(!bad.ok || !bad.issues.empty(), "variable pattern: a column that names nothing is reported");
        std::string err;
        p.features.back().tableColumns = {"holes1.d" + std::to_string(dx)};
        const std::string text = serializeProject(p);
        Part back;
        check(parseProject(text, back, &err) && serializeProject(back) == text, "variable pattern: survives saving: " + err);
    }
    auto boxOf = [](const TopoDS_Shape& sh, double lo[3], double hi[3]) {
        Bnd_Box box;
        if (!sh.IsNull()) BRepBndLib::Add(sh, box);
        if (box.IsVoid()) { for (int k = 0; k < 3; ++k) lo[k] = hi[k] = 1e9; return; }
        box.SetGap(0);
        box.Get(lo[0], lo[1], lo[2], hi[0], hi[1], hi[2]);
    };
    { // Move/Copy Body: moved, copied twice, scaled about its center.
        Part p; prim(p, "cube1", Shape::Block, Op::Base, 0, 0, 0, 1, 1, 1);
        Feature m; m.id = "move1"; m.kind = Kind::MoveCopy; m.op = Op::NewBody; m.patternTargets = {"cube1"};
        m.x = 3; m.y = m.z = 0; m.a = m.b = m.c = 0;
        p.features.push_back(m);
        Out o = make(p);
        healthy(o, "move body");
        double lo3[3], hi3[3];
        boxOf(o.b.shape, lo3, hi3);
        check(o.b.ok && std::abs((lo3[0] + hi3[0]) / 2 - 3) < 1e-6 && std::abs(o.c.volume - 1) < 1e-6, "move body: the block moves 3 along x, volume " + std::to_string(o.c.volume));
        p.features.back().moveCopy = true; p.features.back().moveCount = 2;
        o = make(p);
        healthy(o, "copy body");
        check(o.b.ok && std::abs(o.c.volume - 3) < 1e-6 && o.b.shape.IsNull() == false, "copy body: the block and two copies, volume " + std::to_string(o.c.volume));
        check(hasRoot(o, "move1/1/" + face(p, "cube1", "top")) && hasRoot(o, "move1/2/" + face(p, "cube1", "top")), "copy body: copies' faces are named per copy");
        p.features.back().moveCopy = false; p.features.back().x = 0; p.features.back().moveScale = 2; p.features.back().c = 45;
        o = make(p);
        healthy(o, "scaled body");
        check(o.b.ok && std::abs(o.c.volume - 8) < 1e-6, "move body: scaled twice about its center is 8 times the volume: " + std::to_string(o.c.volume));
        std::string err;
        const std::string text = serializeProject(p);
        Part back;
        check(parseProject(text, back, &err) && serializeProject(back) == text && back.features.back().moveScale == 2, "move body: survives saving: " + err);
    }
    { // Insert Part: a saved block put in, cut out of another, then moved by a Move/Copy Body.
        const std::filesystem::path dir = std::filesystem::temp_directory_path() / "anvil_insert_test";
        std::filesystem::create_directories(dir);
        Part small; prim(small, "block", Shape::Block, Op::Base, 0, 0, 0, 1, 1, 1);
        std::string err;
        check(saveProject(small, (dir / "insert_block.anv").string(), &err), "insert part: saved: " + err);
        Part p; p.folder = dir.string();
        prim(p, "cube1", Shape::Block, Op::Base, 0, 0, 0, 2, 2, 2);
        Feature in; in.id = "insert1"; in.kind = Kind::InsertPart; in.op = Op::Cut; in.file = "insert_block.anv";
        p.features.push_back(in);
        Out o = make(p);
        healthy(o, "insert part as a cut");
        check(o.b.ok && std::abs(o.c.volume - 7) < 1e-6, "insert part: cut from a 2-block leaves 7: " + std::to_string(o.c.volume) + " " + o.b.error);
        p.features.back().op = Op::NewBody;
        Feature m; m.id = "move1"; m.kind = Kind::MoveCopy; m.op = Op::NewBody; m.patternTargets = {"insert1"}; m.x = 0; m.y = 0; m.z = 5; m.a = m.b = m.c = 0;
        p.features.push_back(m);
        o = make(p);
        healthy(o, "insert part moved");
        bool named = false;
        for (const FaceRec& r : o.b.faces) named = named || r.root.rfind("insert1/", 0) == 0;
        double lo3[3], hi3[3];
        boxOf(o.b.shape, lo3, hi3);
        check(o.b.ok && named && std::abs(o.c.volume - 9) < 1e-6 && std::abs(hi3[2] - 6) < 1e-6, "insert part: a body of its own, named after it, moved up 5 (its top from 1 to 6): " + std::to_string(o.c.volume) + " top " + std::to_string(hi3[2]));
        const std::string text = serializeProject(p);
        Part back;
        check(parseProject(text, back, &err) && serializeProject(back) == text && back.features[1].file == "insert_block.anv", "insert part: survives saving: " + err);
        // Changing the inserted file changes the part, even with the rebuild cache.
        Part bigger; prim(bigger, "block", Shape::Block, Op::Base, 0, 0, 0, 1, 1, 2);
        saveProject(bigger, (dir / "insert_block.anv").string(), &err);
        RebuildCache cache;
        Build first = rebuild(p, &cache);
        check(first.ok, "insert part: builds with a cache");
        std::filesystem::remove(dir / "insert_block.anv");
        Build gone = rebuild(p, &cache);
        check(!gone.ok, "insert part: a missing file is an error, not the cached shape");
    }
}

// Sketch text: letters laid along a line and an arc, on both sides and both ways, extruded into valid solids; the
// letters follow their guide and their values, keep their ids, and survive saving.
static void textTests() {
    if (skFonts().empty()) { check(false, "text: no font found in Windows' fonts"); return; }
    const double kPi = 3.14159265358979323846;
    {
        // Arial's 8: both holes bridged to the same corner of its waist. The second bridge went in at the wrong copy of
        // that corner, folding the cap over the notch (562 UV overlaps); bridges now have to leave into the face.
        Part eight;
        std::string whyLoad;
        check(loadProject("tests/parts/text_eight_two_holes.anv", eight, &whyLoad), "text: the 8 part loads: " + whyLoad);
        Out o = make(eight);
        healthy(o, "text: Arial's 8, two holes on one corner");
    }
    {
        // Argon Sans Bold's A: a mesh line ran along its hole's edge, twice on the same edge.
        Part capital;
        std::string whyLoad;
        check(loadProject("tests/parts/text_a_line_along_hole.anv", capital, &whyLoad), "text: the A part loads: " + whyLoad);
        check(serializeProject(capital).find("font=ArgonSans-") != std::string::npos && serializeProject(capital).find("AnvilSans") == std::string::npos, "text: a part saved with Anvil Sans opens in Argon Sans");
        Out o = make(capital);
        healthy(o, "text: Argon Sans's A, a line along its hole's edge");
    }
    struct Built { double volume = 0; double box[4] = {1e9, 1e9, -1e9, -1e9}; };
    auto build = [&](const Sketch& s, const std::string& name) {
        Built out;
        for (const SkText& t : s.texts) for (int id : t.points) if (const SkPoint* p = findPoint(s, id)) {
            out.box[0] = std::min(out.box[0], p->x); out.box[1] = std::min(out.box[1], p->y);
            out.box[2] = std::max(out.box[2], p->x); out.box[3] = std::max(out.box[3], p->y);
        }
        Part p; p.sketches = {s};
        Feature e; e.id = "extrude1"; e.kind = Kind::Extrude; e.op = Op::Base; e.sketch = s.id; e.c = 1;
        p.features = {e};
        Out o = make(p);
        const int failed = g_fail;
        healthy(o, "text: " + name);
        if (g_fail != failed) dumpPart(p, "text");
        out.volume = o.c.volume;
        return out;
    };
    // On a line, standing on it: "HO" in Arial-like proportions, the O's hole cut out.
    Sketch s; s.id = "sketch1";
    const int a = skAddPoint(s, 0, 0), b = skAddPoint(s, 40, 0);
    const int line = skAddLine(s, a, b);
    std::string why;
    const int id = skAddText(s, "HO", line, 0, 10, &why);
    check(id != 0 && s.texts.size() == 1 && !s.texts[0].curves.empty(), "text: added along a line: " + why);
    if (!id) return;
    check(findEntity(s, line)->construction, "text: its guide becomes construction");
    check(solveSketch(s).ok, "text: the sketch solves");
    const Built above = build(s, "on a line");
    // Letters 10 high: an H and an O fill well under 10 x 20, and well over a quarter of it once the O's hole is out.
    check(above.volume > 40 && above.volume < 200, "text: plausible volume on a line: " + std::to_string(above.volume));
    check(above.box[1] > -0.5 && above.box[1] < 0.5 && above.box[3] > 9 && above.box[3] < 11.5, "text: stands on the line, capitals 10 high: y " + std::to_string(above.box[1]) + " to " + std::to_string(above.box[3]));
    {
        // The O's hole: the same text without it would be bigger. An O alone against a filled disc of its size.
        Sketch o; o.id = "sketch1";
        const int c = skAddPoint(o, 0, 0), d = skAddPoint(o, 40, 0);
        skAddText(o, "O", skAddLine(o, c, d), 0, 10, nullptr);
        const Built ring = build(o, "an O");
        const double w = ring.box[2] - ring.box[0], h = ring.box[3] - ring.box[1];
        check(ring.volume > 0 && ring.volume < 0.6 * kPi / 4 * w * h, "text: an O has its hole: " + std::to_string(ring.volume) + " against a disc of " + std::to_string(kPi / 4 * w * h));
    }
    const std::vector<int> kept = s.texts[0].curves;
    // Below: hanging under the line, the same letters.
    s.texts[0].below = true;
    check(skApplyGroups(s) && s.texts[0].curves == kept, "text: moving below keeps its curves' ids");
    const Built below = build(s, "under a line");
    check(std::abs(below.volume - above.volume) < 1e-6 * above.volume + 1e-6, "text: same volume under the line");
    check(below.box[3] < 0.5 && below.box[3] > -0.5 && below.box[1] < -9, "text: hangs under the line: y " + std::to_string(below.box[1]) + " to " + std::to_string(below.box[3]));
    // Reversed: reads from the line's end, upside down, so it's under the line and at the far end.
    s.texts[0].below = false;
    s.texts[0].reverse = true;
    skApplyGroups(s);
    const Built reversed = build(s, "reversed on a line");
    check(std::abs(reversed.volume - above.volume) < 1e-6 * above.volume + 1e-6, "text: same volume reversed");
    check(reversed.box[3] < 0.5 && reversed.box[1] < -9 && reversed.box[2] > 37 && reversed.box[0] > 15, "text: reversed starts at the line's end, under it: x " + std::to_string(reversed.box[0]) + " to " + std::to_string(reversed.box[2]));
    s.texts[0].below = true;
    skApplyGroups(s);
    const Built both = build(s, "reversed and below");
    check(both.box[1] > -0.5 && both.box[3] > 9 && both.box[2] > 37, "text: reversed and below stands over the line again, from its end");
    // Following its guide: the line's end moves, and centered text moves with its middle.
    s.texts[0].reverse = false; s.texts[0].below = false; s.texts[0].align = 1;
    skAddConstraint(s, ConType::Distance, a, b, 60);
    check(solveSketch(s).ok, "text: lengthening the guide solves");
    const Built centered = build(s, "centered");
    const double middle = (findPoint(s, a)->x + findPoint(s, b)->x) / 2;
    check(std::abs(findPoint(s, b)->x - findPoint(s, a)->x - 60) < 1e-6, "text: the guide is 60 long");
    check(std::abs((centered.box[0] + centered.box[2]) / 2 - middle) < 2, "text: centered on the lengthened line: x " + std::to_string(centered.box[0]) + " to " + std::to_string(centered.box[2]));
    check(s.texts[0].curves == kept, "text: following the guide keeps the ids");
    // A value from a variable: twice the height, four times the area.
    {
        Part p; p.variables = {{"h", "20"}}; p.sketches = {s};
        p.sketches[0].texts[0].heightExpr = "h";
        Feature e; e.id = "extrude1"; e.kind = Kind::Extrude; e.op = Op::Base; e.sketch = "sketch1"; e.c = 1;
        p.features = {e};
        Out o = make(p);
        healthy(o, "text: height from a variable");
        check(std::abs(o.c.volume - 4 * centered.volume) < 0.02 * 4 * centered.volume, "text: twice the height from a variable, four times the volume: " + std::to_string(o.c.volume));
        // Saving and loading keeps it whole, with the same ids.
        p.sketches[0].texts[0].text = "H\tO%"; // characters the file has to escape
        Part back; std::string whyLoad;
        check(parseProject(serializeProject(p), back, &whyLoad) && back.sketches[0].texts.size() == 1, "text: survives saving: " + whyLoad);
        if (!back.sketches[0].texts.empty()) {
            const SkText& t = back.sketches[0].texts[0];
            check(t.text == "H\tO%" && t.heightExpr == "h" && t.align == 1 && t.curve == line && t.curves == kept && t.font == s.texts[0].font, "text: its settings and ids come back");
        }
        p.sketches[0].texts[0].text = "HO";
        Part back2; parseProject(serializeProject(p), back2, nullptr);
        Out again = make(back2);
        healthy(again, "text: loaded");
        check(std::abs(again.c.volume - o.c.volume) < 1e-6 * o.c.volume, "text: the loaded part builds the same");
        check(again.b.resolved.sketches[0].texts.size() == 1 && again.b.resolved.sketches[0].texts[0].curves == kept, "text: loading and rebuilding keeps the ids");
    }
    // Changing the string makes new letters, and deleting a letter's curve leaves plain curves.
    s.texts[0].text = "A8";
    skApplyGroups(s);
    check(solveSketch(s).ok, "text: new letters solve");
    build(s, "A and 8, letters with holes");
    for (const char* letters : {"A", "B", "8", "e", "g", "Q", "%", "&", "@", "R", "a", "s"}) {
        Sketch one; one.id = "sketch1";
        const int c = skAddPoint(one, 0, 0), d = skAddPoint(one, 40, 0);
        skAddText(one, letters, skAddLine(one, c, d), 0, 10, nullptr);
        one.texts[0].font = "arial.ttf";
        skApplyGroups(one);
        build(one, std::string("the letter ") + letters);
    }
    // Argon Sans is what new text starts in, so every letter of every weight has to make a solid: Manrope's own overlap.
    {
        Sketch first; first.id = "sketch1";
        skAddText(first, "A", skAddLine(first, skAddPoint(first, 0, 0), skAddPoint(first, 40, 0)), 0, 10, nullptr);
        check(first.texts.size() == 1 && first.texts[0].font == "ArgonSans-Regular.ttf", "text: new text is in Argon Sans");
    }
    for (const char* font : {"ArgonSans-Regular.ttf", "ArgonSans-Medium.ttf", "ArgonSans-SemiBold.ttf", "ArgonSans-Bold.ttf"})
        for (const char* letters : {"ABCDEFGHIJKLM", "NOPQRSTUVWXYZ", "abcdefghijklm", "nopqrstuvwxyz", "0123456789", ",;'\"$%&@#()[]", "A","B","C","D","E","F","G","H","I","J","K","L","M", "\xC3\xA9\xC3\xA8\xC3\xAA\xC3\xAB\xC3\xA7\xC3\xA0\xC3\xB9\xC5\x93\xC3\x98"}) {
            Sketch one; one.id = "sketch1";
            skAddText(one, letters, skAddLine(one, skAddPoint(one, 0, 0), skAddPoint(one, 300, 0)), 0, 10, nullptr);
            one.texts[0].font = font;
            skApplyGroups(one);
            build(one, std::string(font) + " " + letters);
        }
    Sketch plain = s;
    skDeleteEntity(plain, plain.texts[0].curves[0]);
    check(plain.texts.empty(), "text: deleting a letter's curve leaves plain curves");
    Sketch none = s;
    skDeleteText(none, none.texts[0].id);
    check(none.texts.empty() && none.entities.size() == 1 && none.points.size() == 2, "text: deleting the text takes its letters");
    // Free text: from a point at an angle, then along an arc on both sides.
    {
        Sketch f; f.id = "sketch1";
        const int at = skAddPoint(f, 5, 5);
        check(skAddText(f, "Ab", 0, at, 4, nullptr) != 0, "text: free text from a point");
        f.texts[0].angle = 90;
        skApplyGroups(f);
        const Built up = build(f, "free text at 90 degrees");
        check(up.box[2] < 5.5 && up.box[3] > 9, "text: at 90 degrees it reads upward, left of its point");
    }
    for (const bool reverse : {false, true})
        for (const bool under : {false, true}) {
            Sketch arc; arc.id = "sketch1";
            const int c = skAddPoint(arc, 0, 0), p0 = skAddPoint(arc, 30, 0), p1 = skAddPoint(arc, -30, 0);
            const int guide = skAddArc(arc, c, p0, p1); // the upper half, counter-clockwise
            check(skAddText(arc, "ARC", guide, 0, 5, nullptr) != 0, "text: along an arc");
            arc.texts[0].align = 1; arc.texts[0].below = under; arc.texts[0].reverse = reverse;
            skApplyGroups(arc);
            const std::string name = std::string("on an arc") + (reverse ? ", reversed" : "") + (under ? ", below" : "");
            const Built r = build(arc, name);
            // Outside the circle when standing on it read counter-clockwise, or hanging under it read clockwise.
            double nearest = 1e9, farthest = 0;
            for (int pid : arc.texts[0].points) if (const SkPoint* q = findPoint(arc, pid)) { const double d = std::hypot(q->x, q->y); nearest = std::min(nearest, d); farthest = std::max(farthest, d); }
            const bool outside = reverse == under;
            check(outside ? nearest > 29 && farthest > 33 : farthest < 31 && nearest < 27, "text: " + name + " sits " + (outside ? "outside" : "inside") + " the arc: " + std::to_string(nearest) + " to " + std::to_string(farthest));
            check(r.volume > 5 && r.volume < 75, "text: " + name + " has a plausible volume: " + std::to_string(r.volume));
        }
}

// The canonical cases of Docs/QuadPlan.md (P0), in mm: each saved as .anv and as today's FBX, for the user to
// retopologize by hand in Blender. Those hand meshes are what the layout mesher is measured against.
static void refParts(const std::string& dir) {
    std::filesystem::create_directories(dir);
    std::vector<std::pair<std::string, Part>> list;
    auto mm = [] { Part p; p.scale = 0.001; return p; };
    auto plate = [&](Part& p, double sx = 60, double sy = 40, double sz = 10) { prim(p, "plate", Shape::Block, Op::Base, 0, 0, 0, sx, sy, sz); };
    auto slotCut = [&](Part& p, const std::string& id, double half, double r, double depth, double z) {
        addBlock(p, id, Op::Cut, 0, 0, z, 1, 1, depth);
        Sketch& s = *sketchOf(p, id);
        s.points.clear(); s.entities.clear(); s.constraints.clear(); s.nextId = 1;
        skAddSlot(s, skAddPoint(s, -half, 0), skAddPoint(s, half, 0), r);
    };
    { Part p = mm(); plate(p); prim(p, "hole", Shape::Cylinder, Op::Cut, 0, 0, -1, 8, 12); list.push_back({"01_plate_hole", p}); }
    { Part p = mm(); plate(p, 60, 30); prim(p, "hole1", Shape::Cylinder, Op::Cut, -8, 0, -1, 6, 12); prim(p, "hole2", Shape::Cylinder, Op::Cut, 8, 0, -1, 6, 12); list.push_back({"02_two_close_holes", p}); }
    { Part p = mm(); plate(p); prim(p, "hole", Shape::Cylinder, Op::Cut, 22, 0, -1, 6, 12); list.push_back({"03_hole_near_edge", p}); }
    { Part p = mm(); prim(p, "tube", Shape::Cylinder, Op::Base, 0, 0, 0, 20, 60); prim(p, "bore", Shape::Cylinder, Op::Cut, 0, 0, -1, 16, 62);
      prim(p, "hole", Shape::Cylinder, Op::Cut, 0, 0, 30, 5, 30, 1, 90); list.push_back({"04_hole_in_tube_wall", p}); }
    { Part p = mm(); prim(p, "main", Shape::Cylinder, Op::Base, 0, 0, 0, 10, 80); prim(p, "branch", Shape::Cylinder, Op::Union, 0, 0, 40, 10, 40, 1, 90); list.push_back({"05_tee_equal", p}); }
    { Part p = mm(); prim(p, "main", Shape::Cylinder, Op::Base, 0, 0, 0, 10, 80); prim(p, "branch", Shape::Cylinder, Op::Union, 0, 0, 40, 6, 40, 1, 90); list.push_back({"06_tee_unequal", p}); }
    { Part p = mm(); plate(p); prim(p, "boss", Shape::Cylinder, Op::Union, 0, 0, 10, 8, 10); list.push_back({"07_boss_on_plate", p}); }
    { Part p = mm(); prim(p, "body", Shape::Cylinder, Op::Base, 0, 0, 0, 20, 60); prim(p, "boss", Shape::Cylinder, Op::Union, 0, 0, 30, 6, 30, 1, 90); list.push_back({"08_boss_on_cylinder", p}); }
    { Part p = mm(); plate(p); slotCut(p, "slot", 12, 5, 12, -1); list.push_back({"09_slot", p}); }
    { Part p = mm(); plate(p); addBlock(p, "pocket", Op::Cut, 0, 0, 5, 1, 1, 6);
      Sketch& s = *sketchOf(p, "pocket"); s.points.clear(); s.entities.clear(); s.constraints.clear(); s.nextId = 1;
      skAddPolygon(s, skAddPoint(s, 0, 0), 10, 0, 6); list.push_back({"10_hex_pocket", p}); }
    { Part p = mm(); plate(p); prim(p, "hole", Shape::Cylinder, Op::Cut, 0, 0, -1, 4, 12); prim(p, "bore", Shape::Cylinder, Op::Cut, 0, 0, 6, 7, 5); list.push_back({"11_counterbore", p}); }
    { Part p = mm(); plate(p); prim(p, "hole", Shape::Cylinder, Op::Cut, 0, 0, -1, 6, 12);
      p.features.push_back(blend("chamfer1", Kind::Chamfer, 1.5, {{face(p, "hole", "wall"), face(p, "plate", "top")}})); list.push_back({"12_chamfered_hole", p}); }
    { Part p = mm(); prim(p, "box", Shape::Block, Op::Base, 0, 0, 0, 40, 40, 40);
      const std::string top = face(p, "box", "top"), front = face(p, "box", "front"), right = face(p, "box", "right");
      p.features.push_back(blend("fillet1", Kind::Fillet, 5, {{top, front}, {top, right}, {front, right}})); list.push_back({"13_filleted_box_corner", p}); }
    { Part p = mm(); plate(p, 60, 40, 20); p.features.push_back(blend("fillet1", Kind::Fillet, 6, {{face(p, "plate", "top"), face(p, "plate", "front")}}));
      prim(p, "hole", Shape::Cylinder, Op::Cut, 0, 0, 14, 4, 30, 1, 90); list.push_back({"14_fillet_into_hole", p}); }
    { Part p = mm(); plate(p, 80, 30); prim(p, "hole", Shape::Cylinder, Op::Cut, -27, 0, -1, 5, 12);
      Feature row; row.id = "linear1"; row.kind = Kind::LinearPattern; row.op = Op::Union; row.a = 4; row.b = 18; row.axis = 0; row.patternTargets = {"hole"};
      p.features.push_back(row); list.push_back({"15_hole_pattern", p}); }
    { Part p = mm(); plate(p, 60, 40, 5); prim(p, "wall", Shape::Block, Op::Union, 0, 17.5, 5, 60, 5, 30); prim(p, "rib", Shape::Block, Op::Union, 0, 5, 5, 4, 20, 15); list.push_back({"16_rib", p}); }
    { Part p = mm(); prim(p, "hub", Shape::Cylinder, Op::Base, 0, 0, 0, 15, 20); prim(p, "leg", Shape::Block, Op::Union, 30, 0, 0, 40, 10, 10); list.push_back({"17_hub_and_leg", p}); }
    { Part p = mm(); prim(p, "cyl", Shape::Cylinder, Op::Base, 0, 0, 0, 15, 40); list.push_back({"18_cylinder", p}); }
    { Part p = mm(); prim(p, "ball", Shape::Sphere, Op::Base, 0, 0, 0, 20); list.push_back({"19_sphere", p}); }
    { Part p = mm(); prim(p, "ring", Shape::Torus, Op::Base, 0, 0, 0, 25, 8); list.push_back({"20_torus", p}); }
    { Part p = mm(); prim(p, "cone", Shape::Cone, Op::Base, 0, 0, 0, 20, 8, 30); list.push_back({"21_truncated_cone", p}); }
    { Part p = mm(); plate(p); list.push_back({"22_block", p}); }
    for (auto& [name, p] : list) {
        saveProject(p, dir + "/" + name + ".anv");
        Out o = make(p);
        if (!o.b.ok || !o.m.ok) { std::printf("  %-26s FAILED: %s\n", name.c_str(), o.b.ok ? "mesh" : o.b.error.c_str()); ++g_fail; continue; }
        std::string err;
        check(writeFbx(o.m, dir + "/" + name + ".fbx", &err), name + " FBX: " + err);
        int score = 0; for (const TopoStat& t : topologyQuality(o.m)) score += t.score();
        std::printf("  %-26s %5zu polys, topology score %d\n", name.c_str(), o.m.polys.size(), score);
        ++g_pass;
    }
}

// 3D sketches and sweeps with guide curves, against sizes worked out by hand.
static void spaceTests() {
    const double kPi = 3.14159265358979323846;
    auto num = [](double v) { return std::to_string(v); };
    auto volume = [](const Out& o) { if (!o.b.ok) return 0.0; GProp_GProps g; BRepGProp::VolumeProperties(o.b.shape, g, 1e-7); return g.Mass() / std::pow(o.b.resolved.scale, 3); }; // to a set accuracy: the plain measure is up to 1% off on rational faces
    auto area = [](const Out& o) { if (!o.b.ok) return 0.0; GProp_GProps g; BRepGProp::SurfaceProperties(o.b.shape, g, 1e-7); return g.Mass() / std::pow(o.b.resolved.scale, 2); };
    auto path3 = [](const std::string& id, std::vector<std::array<double, 3>> at) {
        Sketch s; s.id = id; s.space = true;
        int last = 0;
        for (const auto& p : at) { const int q = skAddPoint(s, p[0], p[1], p[2]); if (last) skAddLine(s, last, q); last = q; }
        return s;
    };
    auto disc = [](const std::string& id, double x, double y, double r, int plane = 0) { Sketch s; s.id = id; s.plane = plane; skAddCircle(s, skAddPoint(s, x, y), r); return s; };
    auto sweep = [](std::vector<std::string> guides, Op op = Op::Base) { Feature f; f.id = "sweep1"; f.kind = Kind::Sweep; f.op = op; f.sketch = "profile"; f.path = "path"; f.sections = std::move(guides); return f; };
    auto wants = [&](const Part& p, double v, const std::string& what, double tol = 1e-4) {
        const Out o = make(p);
        check(o.b.ok && std::abs(volume(o) - v) < tol * v, what + ": volume " + num(v) + ", got " + num(volume(o)) + " " + o.b.error);
        if (o.b.ok) healthy(o, what);
    };
    { // the solver: along each axis with lengths, from places that are off; nothing left to move
        Sketch s = path3("sketch1", {{0.1, 0, 0}, {1.8, 0.2, -0.1}, {2.1, 0.1, 2.7}, {2, 1.2, 3.1}});
        const int a = s.points[0].id, d = s.points[3].id, l0 = s.entities[0].id, l1 = s.entities[1].id, l2 = s.entities[2].id;
        check(solveSketch(s).dof == 12, "four free points in space have 12 ways to move, got " + std::to_string(solveSketch(s).dof));
        skAddConstraint(s, ConType::Fix, a, 0, 0, 0, 0);
        skAddConstraint(s, ConType::Horizontal, l0); skAddConstraint(s, ConType::AlongZ, l1); skAddConstraint(s, ConType::Vertical, l2);
        skAddConstraint(s, ConType::Distance, a, s.points[1].id, 2); skAddConstraint(s, ConType::Distance, s.points[1].id, s.points[2].id, 3); skAddConstraint(s, ConType::Distance, s.points[2].id, d, 1);
        SolveResult r = solveSketch(s);
        const SkPoint* e = findPoint(s, d);
        check(r.ok && r.dof == 0 && r.redundant.empty() && std::hypot(e->x - 2, e->y - 1, e->z - 3) < 1e-7, "a 3D path along X, Z and Y, 2, 3 and 1 long, ends at (2, 1, 3) fully defined: dof " + std::to_string(r.dof) + ", at " + num(e->x) + " " + num(e->y) + " " + num(e->z));
        const int more = skAddConstraint(s, ConType::Perpendicular, l0, l1);
        r = solveSketch(s);
        check(std::find(r.redundant.begin(), r.redundant.end(), more) != r.redundant.end(), "Perpendicular between two lines already along X and Z is redundant");
        Sketch open = path3("sketch1", {{0, 0, 0}, {1, 0, 0}});
        skAddConstraint(open, ConType::Fix, open.points[0].id, 0, 0, 0, 0);
        skAddConstraint(open, ConType::Distance, open.points[0].id, open.points[1].id, 1);
        SkDrag pull{open.points[1].id, 0, 0}; pull.z = 5;
        r = solveSketch(open, &pull);
        check(r.ok && std::abs(std::hypot(open.points[1].x, open.points[1].y, open.points[1].z) - 1) < 1e-7 && open.points[1].z > 0.9, "a dragged end 1 from a fixed point swings up and stays 1 away, at z " + num(open.points[1].z));
        Part p, back; std::string why;
        p.sketches = {s};
        check(parseProject(serializeProject(p), back, &why) && back.sketches.size() == 1 && back.sketches[0].space && serializeProject(back) == serializeProject(p) && std::abs(findPoint(back.sketches[0], d)->z - 3) < 1e-7, "a 3D sketch survives saving: " + why);
    }
    { // a dimension laid out flat: 3 across, 4 up, 5 between
        Sketch s = path3("sketch1", {{1, 1, 1}, {4, 1, 1}, {4, 1, 5}});
        Sketch flat;
        const double toward[3] = {0, 0, 1};
        check(skFlatten(s, {s.points[0].id, s.points[2].id}, toward, flat) && flat.points.size() == 2 && std::abs(std::hypot(flat.points[1].x - flat.points[0].x, flat.points[1].y - flat.points[0].y) - 5) < 1e-9, "two points of a 3D sketch, laid out flat, keep their distance of 5");
        check(skFlatten(s, {s.entities[0].id, s.entities[1].id}, toward, flat), "two lines that meet in space lie in one plane");
    }
    { // a tube along a path with rounded corners in two planes: its section times its length
        Part p;
        Sketch way = path3("path", {{0, 0, 0}, {0, 0, 5}, {4, 0, 5}, {4, 6, 5}});
        std::string why;
        check(skSpaceFillet(way, way.points[1].id, 1, &why) && skSpaceFillet(way, way.entities[1].p1, 1, &why), "both corners of a 3D path round: " + why);
        const SolveResult r = solveSketch(way);
        check(r.ok && r.redundant.empty(), "the rounded 3D path solves");
        p.sketches = {disc("profile", 0, 0, 0.25), way};
        p.features = {sweep({})};
        wants(p, kPi * 0.0625 * (4 + 2 + 5 + kPi), "a tube along a 3D path with two rounded corners");
        const int rounds = (int)std::count_if(way.entities.begin(), way.entities.end(), [](const SkEntity& e) { return e.type == SkType::Arc; });
        check(rounds == 2, "two arcs in the rounded path, got " + std::to_string(rounds));
    }
    { // a sharp 3D corner is mitered: the section times the length of its middle line
        Part p;
        p.sketches = {disc("profile", 0, 0, 0.25), path3("path", {{0, 0, 0}, {0, 0, 5}, {4, 0, 5}, {4, 6, 5}})};
        p.features = {sweep({})};
        wants(p, kPi * 0.0625 * 15, "a tube along a 3D path with sharp corners", 1e-3);
    }
    { // guides. One turns and scales the profile; its 1 radius grows to 2, a cone frustum
        Part p;
        const Sketch up = path3("path", {{0, 0, 0}, {0, 0, 10}}), ring = disc("profile", 0, 0, 1);
        p.sketches = {ring, up, path3("guide1", {{1, 0, 0}, {2, 0, 10}})};
        p.features = {sweep({"guide1"})};
        wants(p, kPi * 10 / 3 * 7, "a sweep with a guide going from 1 to 2 away");
        Part back; std::string why;
        check(parseProject(serializeProject(p), back, &why) && back.features[0].sections == p.features[0].sections, "a sweep's guide curves survive saving: " + why);
        Part shell = p;
        shell.features[0].surface = true; shell.features[0].op = Op::NewBody;
        const Out s = make(shell);
        check(s.b.ok && std::abs(area(s) - kPi * 3 * std::sqrt(101.0)) < 0.01, "the same as a surface: area " + num(kPi * 3 * std::sqrt(101.0)) + ", got " + num(area(s)) + " " + s.b.error);
        Part tip = p;
        tip.sketches[2] = path3("guide1", {{1, 0, 0}, {0, 0, 10}});
        wants(tip, kPi * 10 / 3, "a sweep whose guide meets the path ends in a point, a cone");
        Part two = p;
        two.sketches.push_back(path3("guide2", {{-1, 0, 0}, {-1, 0, 10}}));
        two.features[0].sections = {"guide1", "guide2"};
        wants(two, kPi * 10 / 3 * (1 + 1.5 + 2.25), "a sweep between two guides on opposite sides");
        Part three = p;
        three.sketches.push_back(path3("guide2", {{-1, 0, 0}, {-2, 0, 10}}));
        three.sketches.push_back(path3("guide3", {{0, 1, 0}, {0, 1, 10}}));
        three.features[0].sections = {"guide1", "guide2", "guide3"};
        wants(three, kPi * 15, "three guides stretch the circle into a 2 by 1 ellipse");
        Part hole;
        prim(hole, "cube1", Shape::Block, Op::Base, 0, 0, 0, 6, 6, 10);
        for (const Sketch& k : p.sketches) hole.sketches.push_back(k);
        hole.features.push_back(sweep({"guide1"}, Op::Cut));
        wants(hole, 360 - kPi * 10 / 3 * 7, "a sweep cut with a guide");
        Part hollow = p; // a 2 by 1 rectangle with a hole, its guide on a corner
        Sketch frame; frame.id = "profile";
        skAddRectangle(frame, -1, -0.5, 1, 0.5);
        skAddCircle(frame, skAddPoint(frame, 0, 0), 0.25);
        hollow.sketches[0] = frame;
        hollow.sketches[2] = path3("guide1", {{1, 0.5, 0}, {2, 1, 10}});
        wants(hollow, (2 - kPi * 0.0625) * 10 / 3 * 7, "a hollow rectangle swept with a guide");
        Part missing = p;
        missing.features[0].sections = {"gone"};
        check(!make(missing).b.error.empty(), "a guide curve that's gone is reported");
    }
    { // the same frustum, its wall measured on the surface itself: 1 + z/10 from the axis everywhere
        Part p;
        p.sketches = {disc("profile", 0, 0, 1), path3("path", {{0, 0, 0}, {0, 0, 10}}), path3("guide1", {{1, 0, 0}, {2, 0, 10}})};
        p.features = {sweep({"guide1"})};
        const Out o = make(p);
        double worst = 0;
        int walls = 0;
        const double k = o.b.resolved.scale;
        for (const FaceRec& r : o.b.faces) {
            BRepAdaptor_Surface a(r.face);
            if (a.GetType() == GeomAbs_Plane) continue;
            ++walls;
            for (int i = 0; i <= 40; ++i) for (int j = 0; j <= 10; ++j) {
                const gp_Pnt q = a.Value(a.FirstUParameter() + (a.LastUParameter() - a.FirstUParameter()) * i / 40, a.FirstVParameter() + (a.LastVParameter() - a.FirstVParameter()) * j / 10);
                worst = std::max(worst, std::abs(std::hypot(q.X(), q.Y()) / k - 1 - q.Z() / k / 10));
            }
        }
        check(walls > 0 && worst < 1e-9, "a guided sweep's wall follows its guide, off by at most " + std::to_string(worst * 1e6) + "e-6 over " + std::to_string(walls) + " faces");
    }
    { // a guide round a bend and round a closed path
        Part p;
        auto wall = [&](const std::string& what) { // every spot of the wall, 1 from the 5 radius circle
            const Out o = make(p);
            double worst = 0;
            const double k = o.b.resolved.scale;
            int walls = 0;
            for (const FaceRec& r : o.b.faces) {
                BRepAdaptor_Surface a(r.face);
                if (a.GetType() == GeomAbs_Plane) continue;
                ++walls;
                for (int i = 0; i <= 40; ++i) for (int j = 0; j <= 200; ++j) {
                    const gp_Pnt q = a.Value(a.FirstUParameter() + (a.LastUParameter() - a.FirstUParameter()) * i / 40, a.FirstVParameter() + (a.LastVParameter() - a.FirstVParameter()) * j / 200);
                    worst = std::max(worst, std::abs(std::hypot(std::hypot(q.X(), q.Y()) / k - 5, q.Z() / k) - 1));
                }
            }
            check(walls > 0 && worst < 1e-5, what + ": the wall stays 1 from the path, off by at most " + std::to_string(worst * 1e6) + "e-6");
        };
        Sketch ringPath = disc("path", 0, 0, 5), ringGuide = disc("guide1", 0, 0, 6);
        p.sketches = {disc("profile", 5, 0, 1, 1), ringPath, ringGuide};
        p.features = {sweep({"guide1"})};
        wants(p, 2 * kPi * 5 * kPi, "a closed path with a guide beside it makes a torus", 1e-3);
        wall("torus");
        Part pipe = p;
        skAddCircle(pipe.sketches[0], pipe.sketches[0].points[0].id, 0.5);
        wants(pipe, 2 * kPi * 5 * kPi * 0.75, "a hollow ring with a guide beside it", 1e-3);
        auto quarter = [&](const std::string& id, double r) { Sketch s; s.id = id; const int c = skAddPoint(s, 0, 0); skAddArc(s, c, skAddPoint(s, r, 0), skAddPoint(s, 0, r)); return s; };
        p.sketches = {disc("profile", 5, 0, 1, 1), quarter("path", 5), quarter("guide1", 6)};
        wants(p, 2 * kPi * 5 * kPi / 4, "a quarter bend with a guide beside it", 1e-3);
        wall("quarter bend");
        // A corner, then a bend: straight up 5, then a quarter turn of radius 5 from square to it, the guide 1 outside.
        Sketch way; way.id = "path"; way.plane = 1;
        const int a0 = skAddPoint(way, 0, 0), a1 = skAddPoint(way, 0, 5), a2 = skAddPoint(way, 5, 10), ac = skAddPoint(way, 5, 5);
        skAddLine(way, a0, a1); skAddArc(way, ac, a2, a1);
        Sketch side; side.id = "guide1"; side.plane = 1;
        const int b0 = skAddPoint(side, -1, 0), b1 = skAddPoint(side, -1, 5), b2 = skAddPoint(side, 5, 11), bc = skAddPoint(side, 5, 5);
        skAddLine(side, b0, b1); skAddArc(side, bc, b2, b1);
        p.sketches = {disc("profile", 0, 0, 1), way, side};
        wants(p, kPi * 5 + 2 * kPi * 5 * kPi / 4, "a straight then a bend with a guide beside it", 1e-3);
        p.sketches = {disc("profile", 0, 0, 1), path3("path", {{0, 0, 0}, {0, 0, 5}, {5, 0, 5}}), path3("guide1", {{-1, 0, 0}, {-1, 0, 6}, {5, 0, 6}})};
        wants(p, kPi * 10, "a sharp corner with a guide beside it", 1e-3);
    }
    { // lofts with guide curves
        auto loft = [](std::vector<std::string> guides, std::vector<std::string> profiles = {"a", "b"}) { Feature f; f.id = "loft1"; f.kind = Kind::Loft; f.op = Op::Base; f.sections = std::move(profiles); f.loftGuides = std::move(guides); return f; };
        auto up = [](Sketch s, double z) { s.offset = z; return s; };
        auto square = [](const std::string& id, double h) { Sketch s; s.id = id; const int q[4] = {skAddPoint(s, -h, -h), skAddPoint(s, h, -h), skAddPoint(s, h, h), skAddPoint(s, -h, h)}; for (int i = 0; i < 4; ++i) skAddLine(s, q[i], q[(i + 1) % 4]); return s; };
        auto bulge = [&](const std::string& id, double x, double y) { return path3(id, {{x, y, 0}, {2 * x, 2 * y, 5}, {x, y, 10}}); };
        Part p;
        p.sketches = {disc("a", 0, 0, 1), up(disc("b", 0, 0, 1), 10), bulge("g1", 1, 0), bulge("g2", -1, 0)};
        p.features = {loft({"g1"})};
        wants(p, kPi * 12.5, "a loft between circles, one guide out to twice the radius halfway: stretched and shifted");
        p.features = {loft({"g1", "g2"})};
        wants(p, kPi * 15, "a loft between circles, two opposite guides out to twice the radius halfway");
        Part back; std::string why;
        check(parseProject(serializeProject(p), back, &why) && back.features.size() == 1 && back.features[0].loftGuides == p.features[0].loftGuides && back.features[0].sections == p.features[0].sections, "a loft's guides survive saving: " + why);
        Sketch right, left; right.id = "g1"; left.id = "g2"; right.plane = left.plane = 1;
        { const int c = skAddPoint(right, 0, 5), s = skAddPoint(right, 1, 0), e = skAddPoint(right, 1, 10); skAddArc(right, c, s, e); }
        { const int c = skAddPoint(left, 0, 5), s = skAddPoint(left, -1, 10), e = skAddPoint(left, -1, 0); skAddArc(left, c, s, e); }
        p.sketches = {disc("a", 0, 0, 1), up(disc("b", 0, 0, 1), 10), right, left};
        wants(p, kPi * (5 + 26 * std::asin(5 / std::sqrt(26.0))), "a loft between circles, two arcs as guides, one drawn downwards");
        p.sketches = {square("a", 1), up(square("b", 1), 10), bulge("g1", 1, 1), bulge("g2", -1, 1), bulge("g3", -1, -1), bulge("g4", 1, -1)};
        p.features = {loft({"g3", "g1", "g4", "g2"})};
        wants(p, 280.0 / 3, "a loft between squares, a guide on each corner");
        p.features = {loft({"g1", "g2", "g3", "g4"}, {"a", "m", "b"})};
        p.sketches.push_back(up(square("m", 2), 5));
        wants(p, 280.0 / 3, "the same through a third profile halfway");
        p.sketches = {disc("a", 0, 0, std::sqrt(2.0)), up(square("b", 1), 10), bulge("g1", 1, 1), bulge("g2", -1, 1), bulge("g3", -1, -1), bulge("g4", 1, -1)};
        p.features = {loft({"g1", "g2", "g3", "g4"})};
        const Out o = make(p);
        check(o.b.ok, "a circle to a square along four guides: " + o.b.error);
        if (o.b.ok) {
            healthy(o, "a circle to a square along four guides");
            const double k = o.b.resolved.scale;
            double worst = 0;
            for (double t : {0.1, 0.37, 0.5, 0.8}) {
                const double r = 1 + (t < 0.5 ? 2 * t : 2 - 2 * t);
                BRepExtrema_DistShapeShape d(BRepBuilderAPI_MakeVertex(gp_Pnt(r * k, r * k, 10 * t * k)).Shape(), TopExp_Explorer(o.b.shape, TopAbs_SHELL).Current());
                worst = std::max(worst, d.Value() / k);
            }
            check(worst < 1e-5, "its surface stays on the guides, off by " + num(worst));
        }
        p.sketches = {disc("a", 0, 0, 1), up(disc("b", 0, 0, 1), 10), bulge("g1", 1.5, 0)};
        p.features = {loft({"g1"})};
        const Out off = make(p);
        check(!off.b.ok && off.b.error.find("doesn't touch") != std::string::npos, "a guide that misses the profiles says so: " + off.b.error);
        Sketch l0, l1; l0.id = "a"; l1.id = "b"; l1.offset = 2;
        for (Sketch* s : {&l0, &l1}) { const int a = skAddPoint(*s, 0, 0), b = skAddPoint(*s, 1, 0); skAddLine(*s, a, b); }
        p.sketches = {l0, l1, path3("g1", {{1, 0, 0}, {2, 0, 1}, {1, 0, 2}})};
        p.features[0].surface = true; p.features[0].op = Op::NewBody;
        const Out sheet = make(p);
        check(sheet.b.ok && std::abs(area(sheet) - 3) < 1e-4, "a lofted surface with a guide on one end has area 3, got " + num(area(sheet)) + " " + sheet.b.error);
        Part cut;
        Feature block; block.id = "extrude1"; block.kind = Kind::Extrude; block.op = Op::Base; block.sketch = "block"; block.c = 10;
        cut.sketches = {square("block", 4), disc("a", 0, 0, 1), up(disc("b", 0, 0, 1), 10), bulge("g1", 1, 0), bulge("g2", -1, 0)};
        Feature hole = loft({"g1", "g2"}); hole.op = Op::Cut;
        cut.features = {block, hole};
        wants(cut, 640 - kPi * 15, "a loft cut with two guides");
        // The rest of SolidWorks' settings.
        const double z = 10;
        Part s;
        s.sketches = {square("a", 1), up(square("b", 1), z)};
        auto set = [&](std::function<void(Feature&)> fn) { Feature f = loft({}); fn(f); s.features = {f}; };
        set([](Feature& f) { f.loftEnds[0].type = f.loftEnds[1].type = 2; });
        wants(s, 40, "square to both profiles, a straight bar stays one");
        set([](Feature& f) { f.thin = true; f.thickness = 0.5; });
        wants(s, (9 - 4) * z, "a thin loft, outward");
        set([](Feature& f) { f.thin = true; f.thickness = 0.5; f.thinSide = 2; });
        wants(s, (6.25 - 2.25) * z, "a thin loft, half each way");
        s.sketches = {square("a", 1), up(square("b", 2), z)};
        set([](Feature& f) { f.loftEnds[0].type = f.loftEnds[1].type = 2; }); // half side 1 + 3t^2 - 2t^3, squared, 4 times
        wants(s, 40 * (1 + 2 * 0.5 + (9.0 / 5 - 12.0 / 6 + 4.0 / 7)), "square to both profiles, from a square to one twice as large");
        set([&](Feature& f) { f.loftEnds[0].type = 2; f.loftEnds[0].angle = std::atan(0.1) * 180 / kPi; f.loftEnds[1] = f.loftEnds[0]; f.loftEnds[1].angle *= -1; });
        wants(s, 40 * (1 + 1 + 1.0 / 3), "drafted at both ends along its own straight walls");
        {
            Part d; d.sketches = {square("a", 1), up(square("b", 1), z)};
            Feature f = loft({}); f.loftEnds[0].type = 1; PlaneRef axis; axis.type = PlaneRef::Axis; axis.key = "2"; f.loftEnds[0].dir = {axis};
            d.features = {f};
            wants(d, 40, "leaving along the Z axis");
            Part again; std::string bad;
            Feature all = f; all.loftCenter = "c"; all.loftClosed = all.loftMerge = all.loftMicro = true; all.loftInfluence = 2; all.loftGuides = {"g1", "g2"}; all.loftEnd(3).type = 3; all.loftEnd(3).flip = true; all.loftSections = 12; all.loftStarts["a"] = 3; all.loftEnds[0].lengths[2] = 1.5; all.thin = true; all.thinSide = 3; all.thickness = 0.3; all.thickness2 = 0.2; all.loftEnds[1].angle = 12; d.features = {all};
            check(parseProject(serializeProject(d), again, &bad) && serializeProject(again) == serializeProject(d) && again.features[0].loftEnds[0].dir.size() == 1 && again.features[0].loftClosed && again.features[0].loftCenter == "c" && again.features[0].loftGuideEnds.size() == 2 && again.features[0].loftGuideEnds[1].flip && again.features[0].loftSections == 12 && again.features[0].loftStarts == all.loftStarts && again.features[0].loftEnds[0].lengths == all.loftEnds[0].lengths && again.features[0].thickness2 == 0.2, "a loft's settings survive saving: " + bad);
        }
        { // on from a block's walls
            Part t; t.sketches = {square("base", 1), up(square("a", 1), 2), up(square("b", 1), 12)};
            Feature below; below.id = "extrude1"; below.kind = Kind::Extrude; below.op = Op::Base; below.sketch = "base"; below.c = 2;
            for (int type : {3, 4}) {
                Feature f = loft({}); f.op = Op::Union; f.loftEnds[0].type = type;
                t.features = {below, f};
                wants(t, 48, type == 3 ? "tangent to a block's walls" : "with the curvature of a block's walls");
            }
        }
        { // along a quarter circle of radius 5: an even bar, so its section times its middle line
            Part q;
            Sketch way; way.id = "c"; way.plane = 1;
            const int c = skAddPoint(way, 5, 0), from = skAddPoint(way, 0, 0), to = skAddPoint(way, 5, 5);
            skAddArc(way, c, to, from);
            Sketch end; end.id = "b"; end.plane = 2; end.offset = 5; { const int p4[4] = {skAddPoint(end, -1, 4), skAddPoint(end, 1, 4), skAddPoint(end, 1, 6), skAddPoint(end, -1, 6)}; for (int i = 0; i < 4; ++i) skAddLine(end, p4[i], p4[(i + 1) % 4]); }
            q.sketches = {square("a", 1), end, way};
            Feature f = loft({}); f.loftCenter = "c"; q.features = {f};
            wants(q, 4 * 5 * kPi / 2, "along a quarter circle as its centerline");
            q.features[0].thin = true; q.features[0].thickness = 0.25; q.features[0].thinSide = 1;
            wants(q, (4 - 2.25) * 5 * kPi / 2, "the same as a thin wall, inward");
            q.sketches[0] = disc("a", 0, 0, 1); q.features[0].thin = false; q.features[0].loftMerge = true;
            const Out o = make(q);
            check(o.b.ok, "a circle to a square along a centerline: " + o.b.error);
            if (o.b.ok) healthy(o, "a circle to a square along a centerline");
        }
        { // closed: four squares round a ring, with and without its wall
            Part r;
            auto at = [&](const std::string& id, int plane, double x, double y) { Sketch q; q.id = id; q.plane = plane; const int p4[4] = {skAddPoint(q, x - 1, y - 1), skAddPoint(q, x + 1, y - 1), skAddPoint(q, x + 1, y + 1), skAddPoint(q, x - 1, y + 1)}; for (int i = 0; i < 4; ++i) skAddLine(q, p4[i], p4[(i + 1) % 4]); return q; };
            Sketch ring; ring.id = "c"; skAddCircle(ring, skAddPoint(ring, 0, 0), 5);
            r.sketches = {at("p1", 1, 5, 0), at("p2", 2, 5, 0), at("p3", 1, -5, 0), at("p4", 2, -5, 0), ring};
            Feature f = loft({}, {"p1", "p2", "p3", "p4"}); f.loftClosed = true; f.loftCenter = "c"; r.features = {f};
            wants(r, 4 * 10 * kPi, "a closed loft round a circle");
            r.features[0].thin = true; r.features[0].thickness = 0.25; r.features[0].thinSide = 1;
            wants(r, (4 - 2.25) * 10 * kPi, "the same, hollow");
        }
        { // merged: a round bar cut at two guides is one face again
            Part m; m.sketches = {disc("a", 0, 0, 1), up(disc("b", 0, 0, 1), 10), path3("g1", {{1, 0, 0}, {1, 0, 10}}), path3("g2", {{-1, 0, 0}, {-1, 0, 10}})};
            Feature f = loft({"g1", "g2"}); f.loftMerge = true; m.features = {f};
            wants(m, 10 * kPi, "a round bar with its two halves merged");
            const Out o = make(m);
            check(o.b.faces.size() == 3, "two guides on a round bar, merged: 3 faces, got " + std::to_string(o.b.faces.size()));
            for (int influence : {1, 2, 3}) { m.features[0].loftMerge = false; m.features[0].loftInfluence = influence; wants(m, 10 * kPi, "straight guides change nothing with influence " + std::to_string(influence)); }
        }
        { // Default: one parabola through three profiles, half sides 1, 2, 1
            Part d; d.sketches = {square("a", 1), up(square("m", 2), 5), up(square("b", 1), 10)};
            Feature f = loft({}, {"a", "m", "b"}); f.loftEnds[0].type = f.loftEnds[1].type = 5; d.features = {f};
            wants(d, 40 * (1 + 8.0 / 6 + 16.0 / 30), "Default end constraints: the parabola through three profiles");
        }
        { // a length of its own at each corner: all alike is the same as one for all, and one more makes it fatter
            Part d; d.sketches = {square("a", 1), up(square("b", 2), 10)};
            Feature f = loft({}); f.loftEnds[0].type = f.loftEnds[1].type = 2;
            for (int p : outlinePoints(d.sketches[0])) f.loftEnds[0].lengths[p] = 1;
            f.loftEnds[0].length = 3; d.features = {f};
            check(f.loftEnds[0].lengths.size() == 4, "a square has four points, got " + std::to_string(f.loftEnds[0].lengths.size()));
            wants(d, 40 * (1 + 2 * 0.5 + (9.0 / 5 - 12.0 / 6 + 4.0 / 7)), "a tangent length at each corner, all 1");
            d.features[0].loftEnds[0].lengths.begin()->second = 3;
            const Out o = make(d);
            check(o.b.ok, "one corner with a longer tangent: " + o.b.error);
            if (o.b.ok) healthy(o, "one corner with a longer tangent");
        }
        { // starting a square from the next corner twists it a quarter turn: half way, straight sides between turned corners leave half the area
            Part t; t.sketches = {square("a", 1), up(square("b", 1), 10)};
            Feature f = loft({});
            const std::vector<int> p = outlinePoints(t.sketches[0]);
            f.loftStarts = {{"a", p[0]}, {"b", p[0]}}; t.features = {f};
            wants(t, 40, "both profiles from the same corner");
            t.features[0].loftStarts["b"] = p[1];
            wants(t, 40 * 2.0 / 3, "from the next corner: a quarter twist");
        }
        { // connectors: corner to corner is the plain loft, to the next corner the same quarter twist as a start point
            Part t; t.sketches = {square("a", 1), up(square("b", 1), 10)};
            Feature f = loft({});
            const std::vector<SkEntity>& e = t.sketches[0].entities;
            for (int i = 0; i < 4; ++i) f.loftConnectors.push_back({{"a", {e[i].id, 0}}, {"b", {e[i].id, 0}}});
            t.features = {f};
            wants(t, 40, "connectors corner to corner");
            for (int i = 0; i < 4; ++i) t.features[0].loftConnectors[i]["b"] = {e[(i + 1) % 4].id, 0};
            wants(t, 40 * 2.0 / 3, "connectors to the next corner: a quarter twist");
            t.features[0].loftConnectors = {{{"a", {e[0].id, 0}}, {"b", {e[0].id, 0}}}, {{"a", {e[0].id, 0.25}}, {"b", {e[0].id, 0.75}}}};
            const Out o = make(t);
            check(o.b.ok && o.b.issues.empty(), "a connector partway along a side: " + o.b.error);
            if (o.b.ok) healthy(o, "a connector partway along a side");
            std::swap(t.features[0].loftConnectors[1]["b"], t.features[0].loftConnectors[0]["b"]);
            t.features[0].loftConnectors.push_back({{"a", {e[0].id, 0.5}}, {"b", {e[0].id, 0.9}}});
            t.features[0].loftConnectors[1]["b"] = {e[2].id, 0.5};
            check(!make(t).b.ok, "connectors that cross should say so");
            Part again;
            std::string why;
            check(parseProject(serializeProject(t), again) && again.features[0].loftConnectors == t.features[0].loftConnectors, "connectors come back from a file");
        }
        { // a model edge as a guide, and a direction from two sketch points
            Part t; t.sketches = {square("a", 1), up(square("b", 1), 10), square("post", 1)};
            for (SkPoint& p : t.sketches[2].points) { p.x = p.x * 0.5 + 1.5; p.y = p.y * 0.5 + 1.5; } // its corner stands on the profiles' corner
            Feature post; post.id = "post1"; post.kind = Kind::Extrude; post.op = Op::Base; post.sketch = "post"; post.c = 10;
            Feature f = loft({}); f.op = Op::NewBody; t.features = {post};
            const Out o = make(t);
            for (const auto& e : o.m.edges) {
                const auto &p = e.poly.front(), &q = e.poly.back();
                if (std::abs(p[0] - 1) < 1e-6 && std::abs(p[1] - 1) < 1e-6 && std::abs(q[0] - 1) < 1e-6 && std::abs(q[1] - 1) < 1e-6) {
                    PlaneRef r; r.type = PlaneRef::Edge; r.key = e.key; r.hint[0] = 1; r.hint[1] = 1; r.hint[2] = 5;
                    f.loftGuides = {edgeCurveId(r)};
                }
            }
            check(f.loftGuides.size() == 1, "the post has an upright edge at the corner");
            f.loftEnds[0].type = 1;
            PlaneRef low; low.type = PlaneRef::Point; low.key = std::string(kSketchPointPrefix) + "a|" + std::to_string(t.sketches[0].points[0].id);
            PlaneRef high = low; high.key = std::string(kSketchPointPrefix) + "b|" + std::to_string(t.sketches[1].points[0].id);
            f.loftEnds[0].dir = {low, high};
            t.features = {post, f};
            const Out done = make(t);
            check(done.b.ok && done.b.issues.empty(), "a loft guided by a model edge, leaving along two points: " + done.b.error + (done.b.issues.empty() ? "" : done.b.issues[0].msg));
            check(std::abs(volume(done) - 50) < 0.005, "a loft guided by a model edge: volume 50, got " + num(volume(done))); // not `wants`: the two bodies share that edge, so together they aren't one clean solid
            Part again;
            check(parseProject(serializeProject(t), again) && again.features[1].loftGuides == f.loftGuides && again.features[1].loftEnds[0].dir.size() == 2, "an edge guide and two points come back from a file");
        }
        { // merged with one body of the two it touches
            Part t; t.sketches = {square("a", 1), up(square("b", 1), 10), square("left", 1), square("right", 1)};
            for (SkPoint& p : t.sketches[2].points) p.x -= 2;
            for (SkPoint& p : t.sketches[3].points) p.x += 2;
            Feature l; l.id = "left1"; l.kind = Kind::Extrude; l.op = Op::Base; l.sketch = "left"; l.c = 10;
            Feature r = l; r.id = "right1"; r.op = Op::NewBody; r.sketch = "right";
            Feature f = loft({}); f.op = Op::Union; f.cutBodies = {"left1"}; t.features = {l, r, f};
            const Out o = make(t);
            int solids = 0;
            if (o.b.ok) for (TopExp_Explorer e(o.b.shape, TopAbs_SOLID); e.More(); e.Next()) ++solids;
            check(o.b.ok && solids == 2, "merged with the left body only: two bodies, not " + std::to_string(solids) + " " + o.b.error);
            check(std::abs(volume(o) - 120) < 0.012, "merged with the left body only: volume 120, got " + num(volume(o))); // not `wants`: the two bodies touch
        }
        { // its own thickness each way, for a loft, a sweep and an extrude alike
            Part t; t.sketches = {square("a", 1), up(square("b", 1), 10), disc("profile", 0, 0, 1), path3("path", {{0, 0, 0}, {0, 0, 5}})};
            Feature f = loft({}); f.thin = true; f.thinSide = 3; f.thickness = 0.5; f.thickness2 = 0.25; t.features = {f};
            wants(t, (9 - 2.25) * 10, "a thin loft, each way its own thickness");
            Feature w = sweep({}); w.thin = true; w.thinSide = 3; w.thickness = 0.5; w.thickness2 = 0.25; t.features = {w};
            wants(t, kPi * (2.25 - 0.5625) * 5, "a thin sweep, each way its own thickness");
            Feature e; e.id = "extrude1"; e.kind = Kind::Extrude; e.op = Op::Base; e.sketch = "profile"; e.c = 5; e.thin = true; e.thinSide = 3; e.thickness = 0.5; e.thickness2 = 0.25; t.features = {e};
            wants(t, kPi * (2.25 - 0.5625) * 5, "a thin extrude, each way its own thickness");
        }
        { // an extrude's second side, its direction, and what a body is left with by its scope
            Part t; t.sketches = {square("a", 1), path3("path", {{0, 0, 0}, {3, 0, 4}})};
            auto block = [](const std::string& id, double from, double depth, Op op) {
                Feature e; e.id = id; e.kind = Kind::Extrude; e.op = op; e.sketch = "a"; e.c = depth;
                if (from) { e.startType = Feature::StartOffset; e.fromDistance = from; }
                return e;
            };
            Feature e = block("extrude1", 0, 5, Op::Base); e.side2 = true; e.c2 = 3; t.features = {e};
            wants(t, 4 * 8, "two sides, 5 one way and 3 the other");
            Part again;
            std::string err;
            check(parseProject(serializeProject(t), again, &err) && again.features[0].side2 && again.features[0].c2 == 3, "a second side survives saving: " + err);
            e.c = -5; t.features = {e};
            wants(t, 4 * 8, "two sides, the first one reversed");
            e.c = 5; e.draft2On = true; e.draftAngle2 = 10; t.features = {e};
            const double small = 2 - 2 * 3 * std::tan(10 * kPi / 180);
            wants(t, 4 * 5 + (4 + small * small + 2 * small) * 3 / 3, "two sides, the second one drafted");
            e = block("extrude1", 0, 5, Op::Base);
            for (const SkPoint& p : t.sketches[1].points) { PlaneRef r; r.type = PlaneRef::Point; r.key = kSketchPointPrefix + std::string("path|") + std::to_string(p.id); e.dirRefs.push_back(r); }
            t.features = {e};
            wants(t, 4 * 4, "along a slanted direction, 5 long and 4 high");
            t.features = {block("extrude1", 0, 5, Op::Base), block("extrude2", 3, 5, Op::Exclude)};
            check(std::abs(volume(make(t)) - 4 * 6) < 0.01, "exclude leaves what only one of the two fills: 24, got " + num(volume(make(t))));
            t.features = {block("extrude1", 0, 5, Op::Base), block("extrude2", 10, 5, Op::NewBody), block("extrude3", 3, 4, Op::Intersect)};
            check(std::abs(volume(make(t)) - 8) < 0.01, "intersect with everything removes the body it misses: 8, got " + num(volume(make(t))));
            t.features[2].scopeTouched = true;
            check(std::abs(volume(make(t)) - 28) < 0.01, "intersect with what it touches keeps the other: 28, got " + num(volume(make(t))));
            t.features[2].scopeTouched = false; t.features[2].cutBodies = {"extrude1"};
            check(std::abs(volume(make(t)) - 28) < 0.01, "intersect with a chosen body keeps the other: 28, got " + num(volume(make(t))));
            e = block("extrude1", 1, 5, Op::Base); e.side2 = true; e.c2 = 3; e.surface = true; t.features = {e};
            const Out sheet = make(t);
            double lo = 1e9, hi = -1e9;
            for (const Vert& v : sheet.m.verts) { lo = std::min(lo, v.p[2]); hi = std::max(hi, v.p[2]); }
            check(sheet.b.ok && std::abs(lo + 2) < 1e-6 && std::abs(hi - 6) < 1e-6, "switched to a surface it keeps its start and both sides: " + sheet.b.error + " " + num(lo) + " to " + num(hi));
        }
        { // one guide with a tangency of its own, the other without
            Part t; t.sketches = {square("a", 1), up(square("b", 1), 10), bulge("g1", 1, 1), bulge("g2", -1, -1)};
            Feature f = loft({"g1", "g2"}); f.loftEnd(2).type = 1; f.loftEnd(2).dir = {}; t.features = {f};
            const Out o = make(t);
            check(o.b.ok && !o.b.issues.empty(), "a guide tangency without its direction warns: " + o.b.error);
            PlaneRef axis; axis.type = PlaneRef::Axis; axis.key = "0"; t.features[0].loftEnd(2).dir = {axis};
            const Out done = make(t);
            check(done.b.ok, "tangency on one guide of two: " + done.b.error);
            if (done.b.ok) healthy(done, "tangency on one guide of two");
        }
        { // the number of sections: few are loose, and the rings to draw follow it
            Part q;
            Sketch way; way.id = "c"; way.plane = 1;
            const int c = skAddPoint(way, 5, 0), from = skAddPoint(way, 0, 0), to = skAddPoint(way, 5, 5);
            skAddArc(way, c, to, from);
            Sketch end; end.id = "b"; end.plane = 2; end.offset = 5; { const int p4[4] = {skAddPoint(end, -1, 4), skAddPoint(end, 1, 4), skAddPoint(end, 1, 6), skAddPoint(end, -1, 6)}; for (int i = 0; i < 4; ++i) skAddLine(end, p4[i], p4[(i + 1) % 4]); }
            q.sketches = {square("a", 1), end, way};
            Feature f = loft({}); f.loftCenter = "c"; f.loftSections = 2; q.features = {f};
            const Out o = make(q);
            check(o.b.ok && o.b.loftRings.count("loft1") && o.b.loftRings.at("loft1").size() == 3, "two sections along a centerline: " + o.b.error);
            if (o.b.ok) healthy(o, "two sections along a centerline");
            q.features[0].loftSections = 40;
            wants(q, 10 * kPi, "forty sections along a centerline");
        }
        { // a thin sweep: the extrude's own wall
            Part w; w.sketches = {disc("profile", 0, 0, 1), path3("path", {{0, 0, 0}, {0, 0, 5}})};
            Feature f = sweep({}); f.thin = true; f.thickness = 0.5; f.thinSide = 2; w.features = {f};
            wants(w, kPi * (1.5625 - 0.5625) * 5, "a thin sweep of a circle");
        }
    }
}

// A round on each side of a pad 28 mm wide, one feature after the other, whose top runs flat, then curving, then round an arc. A
// section square to that top is the same all along, so the volume and area follow from it: a depth d under the top, a strip as
// long as the top runs less the angle it turns times d. The second round is the ball's where one fits beside the first round, and
// ends on that round where none does. Solid and open surface, at sizes that stop short of each other, level, and past.
static void padBothSides(int slice, int of) {
    auto mine = [&, next = 0]() mutable { return next++ % of == slice; };
    const double pi = 3.14159265358979323846, wide = 28;
    const double bx[4] = {44.01567456935128, 52.6061835722085, 63.00772506914937, 81.11617043171209}, by[4] = {23.719620406004985, 7.778511645296121, 0, 0};
    double curveLength = 0, curveArea = 0; // the Bezier's, and what's under it
    const int m = 20000;
    for (int i = 0; i < m; ++i) {
        const double t = (i + 0.5) / m, q = 1 - t;
        const double dx = 3 * (q * q * (bx[1] - bx[0]) + 2 * q * t * (bx[2] - bx[1]) + t * t * (bx[3] - bx[2])), dy = 3 * (q * q * (by[1] - by[0]) + 2 * q * t * (by[2] - by[1]) + t * t * (by[3] - by[2]));
        curveLength += std::hypot(dx, dy) / m;
        curveArea += (q * q * q * by[0] + 3 * q * q * t * by[1]) * dx / m;
    }
    const double half = pi / 2 - std::atan2(by[0], bx[0]), length = 100 * half + curveLength + 120 - bx[3], turn = half; // its start leans by half the arc, its end is level
    const double side = 2500 * half + bx[0] * by[0] + curveArea - 0.5 * (by[0] + 5.388888888888889) * (bx[0] - 10) + 130 * 40;
    struct Arc { double z, depth, r, from, to; }; // of the section: its centre from the first side, and angles from level with it
    auto expected = [&](double r1, double r2) {
        std::vector<Arc> arcs;
        double flat = std::max(0.0, wide - r1 - r2), d2 = r2; // d2: how deep the second starts on its side
        if (r1 + r2 <= wide) arcs = {{r1, r1, r1, 0, pi / 2}, {r2, r2, r2, 0, pi / 2}};
        else if (r2 <= wide / 2) { // it fits: against the first round, inside it
            const double dz = r1 + r2 - wide, dd = std::sqrt(std::max(0.0, (r1 - r2) * (r1 - r2) - dz * dz)), at = std::atan2(dd, dz);
            d2 = r1 - dd;
            arcs = {{r1, r1, r1, 0, at}, {r2, d2, r2, 0, pi - at}};
        } else { // it doesn't: the two cross
            auto deep = [](double r, double z) { return r - std::sqrt(std::max(0.0, r * r - (r - z) * (r - z))); };
            double lo = std::max(0.0, wide - r2), hi = std::min(wide, r1);
            for (int i = 0; i < 100; ++i) { const double z = (lo + hi) / 2; (deep(r1, z) > deep(r2, wide - z) ? lo : hi) = z; }
            arcs = {{r1, r1, r1, 0, std::acos((r1 - lo) / r1)}, {r2, r2, r2, 0, std::acos((r2 - wide + lo) / r2)}};
        }
        double cut = 0, area = flat * length;
        for (const Arc& a : arcs) for (int i = 0; i < m; ++i) {
            const double step = (a.to - a.from) / m, at = a.from + step * (i + 0.5), d = a.depth - a.r * std::sin(at);
            cut += (length * d - turn * d * d / 2) * a.r * std::sin(at) * step;
            area += (length - turn * d) * a.r * step;
        }
        for (double d : {r1, d2}) area += side - (length * d - turn * d * d / 2);
        return std::make_pair(side * wide - cut, area);
    };
    for (const bool sheet : {false, true}) {
        Part p;
        std::string err;
        const std::string file = sheet ? "surface_fillet_pad_both_sides" : "fillet_pad_both_sides";
        check(loadProject("tests/parts/" + file + ".anv", p, &err), file + ": loads: " + err);
        Feature *a = feat(p, "b1"), *b = feat(p, "b2");
        if (!a || !b) continue;
        for (const auto& [r1, r2] : std::vector<std::pair<double, double>>{{5, 5}, {13, 13}, {14, 13.99995}, {14, 14}, {14, 14.00005}, {14, 14.01}, {16, 12}, {12, 16}, {16, 13}, {16, 14}, {16, 14.5}, {15, 15}, {16, 16}, {12, 18}, {20, 20}}) {
            if (!mine()) continue;
            a->radius = r1; b->radius = r2;
            const Build built = rebuild(p);
            const std::string what = file + " at " + std::to_string(r1) + " and " + std::to_string(r2);
            check(built.ok && BRepCheck_Analyzer(built.shape).IsValid(), what + ": builds and is valid: " + built.error);
            if (!built.ok) continue;
            GProp_GProps v, s;
            BRepGProp::VolumeProperties(built.shape, v, 1e-10);
            BRepGProp::SurfaceProperties(built.shape, s, 1e-10);
            const auto [volume, area] = expected(r1, r2);
            double within = 0.01;
            // Level with the first round's border to a hair, the strip between has no face: its width, along the top, up to 50 mm from where the volume is summed.
            if (const double hair = std::abs(wide - r1 - r2); hair < 1e-4) within += hair * length * 50 / 3;
            // As wide as the pad, the ball touches both sides: how deep it sits is a double root, known to half the digits, some 1e-8 m.
            if (r2 == wide / 2 && r1 > r2) within += 1e-5 * wide * length;
            if (!sheet) check(std::abs(v.Mass() * 1e9 - volume) < within, what + ": volume " + std::to_string(v.Mass() * 1e9) + " mm3, expected " + std::to_string(volume));
            else check(std::abs(s.Mass() * 1e6 - area) < within, what + ": area " + std::to_string(s.Mass() * 1e6) + " mm2, expected " + std::to_string(area));
        }
    }
    // The user's pad, curving and with rounded corners, 28 mm wide: 14 mm worked for minutes with no answer, then was refused, and so was 16.
    // What both rounds leave is what each leaves alone, taken together.
    for (const auto& [r1, r2] : std::vector<std::pair<double, double>>{{14, 14}, {16, 16}}) {
        if (!mine()) continue;
        Part p;
        std::string err;
        check(loadProject("tests/parts/fillet_wide_on_both_sides.anv", p, &err), "fillet_wide_on_both_sides: loads: " + err);
        Feature *a = feat(p, "fillet9"), *b = feat(p, "fillet10");
        if (!a || !b) continue;
        a->radius = r1; b->radius = r2;
        const std::string what = "fillet_wide_on_both_sides at " + std::to_string(r1) + " and " + std::to_string(r2);
        const Build both = rebuild(p);
        check(both.ok && BRepCheck_Analyzer(both.shape).IsValid(), what + ": builds and is valid: " + both.error);
        b->suppressed = true;
        const Build first = rebuild(p);
        b->suppressed = false; a->suppressed = true;
        const Build second = rebuild(p);
        if (!both.ok || !first.ok || !second.ok) { check(false, what + ": each round alone builds: " + first.error + second.error); continue; }
        GProp_GProps v, w;
        BRepAlgoAPI_Common left(first.shape, second.shape);
        BRepGProp::VolumeProperties(both.shape, v, 1e-10);
        BRepGProp::VolumeProperties(left.Shape(), w, 1e-10);
        check(std::abs(v.Mass() - w.Mass()) * 1e9 < 0.01, what + ": volume " + std::to_string(v.Mass() * 1e9) + " mm3, " + std::to_string(w.Mass() * 1e9) + " left by the two alone");
    }
    // Sizes refused once: a contact crossed the first round's border (14.8 to 14.97), changed face beside a joint, crossed a face thinner
    // than the places it was asked at (15.8 to 18.4), or was laid on the other round where the ball doesn't fit it. Pinned: from one size
    // to the next they change evenly, while what the two alone leave, cut by the kernel, is 0.3, 1.0 and 0.2 mm3 off at 15.8, 16.5 and
    // 16.9, and nothing at all at 18.4. The other way round, the second round built first, it's the same solid.
    for (const auto& [r1, r2, want] : std::vector<std::tuple<double, double, double>>{{14, 14.1, 54635.876}, {14, 14.5, 54277.633}, {14, 14.8, 54006.759}, {14, 14.95, 53870.66}, {14, 16, 52907.187}, {14, 18, 51032.038},
             {16, 15.8, 51295.580}, {16, 16.5, 50659.141}, {16, 18.4, 48916.019}, {18, 18, 47516.302}, {20, 20, 44070.126},
             // The contact crosses a corner of a third face by 0.0008 mm; the wall across from it is the next one along. So small, the second ball rolls on the first round, and the order matters.
             {16, 12.95, 53489.67}, {16, 12.02, 54616.25}}) for (const bool swapped : {false, true}) {
        if (swapped && (r1 == r2 || r2 < 13)) continue;
        if (!mine()) continue;
        Part p;
        std::string err;
        check(loadProject("tests/parts/fillet_wide_on_both_sides.anv", p, &err), "fillet_wide_on_both_sides: loads: " + err);
        Feature *a = feat(p, "fillet9"), *b = feat(p, "fillet10");
        if (!a || !b) continue;
        a->radius = swapped ? r2 : r1; b->radius = swapped ? r1 : r2;
        const std::string what = "fillet_wide_on_both_sides at " + std::to_string(a->radius) + " and " + std::to_string(b->radius);
        const Build both = rebuild(p);
        check(both.ok && BRepCheck_Analyzer(both.shape).IsValid(), what + ": builds and is valid: " + both.error);
        if (!both.ok) continue;
        GProp_GProps v;
        BRepGProp::VolumeProperties(both.shape, v, 1e-10);
        check(std::abs(v.Mass() * 1e9 - want) < 0.1, what + ": volume " + std::to_string(v.Mass() * 1e9) + " mm3, expected " + std::to_string(want));
    }
}

// Fillets as large as the face they sit on, or larger than part of it: each part here once failed, hung, or built a wrong
// solid. Volumes are worked out by hand where the shape allows it (a fillet of radius r along a length L turning by an angle
// takes L (1 - pi/4) r^2 less the angle times the section's moment about the edge); the others are pinned, and say so.
// Its cases don't depend on each other: `of` slices share them out, each case in exactly one.
static void fullSizeFillets(int slice, int of) {
    auto mine = [&, next = 0]() mutable { return next++ % of == slice; };
    const double pi = 3.14159265358979323846, corner = 1 - pi / 4; // in mm from here on
    auto ridge = [&](double L, double turn, double r) { return -(L * corner * r * r - turn * (corner * r * r * r - r * r * r / 6)); };
    auto open = [](const std::string& file, Part& p) {
        std::string err;
        const bool ok = loadProject("tests/parts/" + file + ".anv", p, &err);
        check(ok, file + ": loads: " + err);
        return ok;
    };
    auto exactVolume = [](const TopoDS_Shape& s) { GProp_GProps g; BRepGProp::VolumeProperties(s, g, 1e-12); return g.Mass() * 1e9; }; // refined until it settles
    auto warned = [](const Build& b) { for (const Issue& i : b.issues) if (i.sev != Issue::Info) return i.msg; return std::string(); };
    // Builds, closed and manifold, one solid, no warning, and the volume. Returns the volume.
    auto solid = [&](const Part& p, const std::string& what, double want, double within) {
        const Out o = make(p);
        check(o.b.ok && o.m.ok, what + ": builds and meshes: " + o.b.error);
        if (!o.b.ok) return 0.0;
        check(o.c.closed() && o.c.nonManifoldEdges == 0 && o.c.flippedEdges == 0, what + ": watertight, manifold, none flipped: open " + std::to_string(o.c.openEdges));
        int solids = 0;
        for (TopExp_Explorer x(o.b.shape, TopAbs_SOLID); x.More(); x.Next()) ++solids;
        check(solids == 1, what + ": one solid, not " + std::to_string(solids));
        check(warned(o.b).empty(), what + ": no warning: " + warned(o.b));
        const double v = exactVolume(o.b.shape);
        if (want > 0) check(std::abs(v - want) <= within, what + ": volume " + std::to_string(v) + " mm3, expected " + std::to_string(want));
        return v;
    };
    auto refused = [&](const Part& p, const std::string& what, const std::string& says) {
        const Build b = rebuild(p);
        check(!b.ok && b.error.find(says) != std::string::npos, what + ": refused, saying \"" + says + "\": " + (b.ok ? "it built" : b.error));
    };
    if (mine()) { // nine smooth edges along a wall 5 high that follows curved faces, the user's part: 5 took a minute and failed
        Part p;
        if (open("fillet_nine_edge_chain", p)) {
            Feature* f = feat(p, "fillet13");
            check(f != nullptr, "nine-edge chain: the part has fillet13");
            if (f) {
                double last = 0;
                for (const auto& [r, want] : std::vector<std::pair<double, double>>{{3, 71150.2446}, {4.9, 71877.6213}, {4.99, 71920.5371}, {5, 71925.3373}}) { // pinned
                    f->radius = r;
                    const double v = solid(p, "nine-edge chain at " + std::to_string(r), want, 5e-2); // the integral over its spline faces moves by 0.015
                    check(v > last, "nine-edge chain at " + std::to_string(r) + ": more material than the size before");
                    last = v;
                }
                f->radius = 5.1;
                refused(p, "nine-edge chain at 5.1", "The most that fits is 5.");
            }
        }
    }
    if (mine()) { // a hole of radius 0.5 through a block 2 wide: from 0.5 up the fillet runs off the block's sides
        auto removed = [&](double r) { // the fillet's depth round the hole, only where the block is, in m3
            const double R = 0.5, H = 1;
            const double at[3] = {R, std::min(R + r, H), std::min(R + r, H * std::sqrt(2.0))};
            double sum = 0;
            for (int k = 0; k < 2; ++k) {
                const int n = 200000;
                for (int i = 0; i < n && at[k + 1] > at[k]; ++i) { // the cosine clears the ends, where it's steep
                    const double a = (i + 0.5) * pi / n, q = at[k] + (at[k + 1] - at[k]) * 0.5 * (1 - std::cos(a)), d = R + r - q;
                    const double turn = 2 * pi - (q > H ? 8 * std::acos(H / q) : 0);
                    sum += q * (r - std::sqrt(std::max(0.0, r * r - d * d))) * std::max(0.0, turn) * (at[k + 1] - at[k]) * 0.5 * std::sin(a) * pi / n;
                }
            }
            return sum;
        };
        Part p;
        if (open("fillet_hole_past_block_sides", p)) if (Feature* f = feat(p, "fillet1")) for (const double r : {0.4, 0.9, 0.95, 1.0, 1.2, 1.5}) {
            f->radius = r;
            const double want = (8 - pi * 0.25 * 2 - removed(r)) * 1e9;
            solid(p, "hole in a block, fillet " + std::to_string(r), want, 800); // the kernel's own accuracy, 1e-4 mm, over the fillet's 8e6 mm2
        }
    }
    if (mine()) { // the user's guardrail, a surface: fillet12 cut a strip off that should stay. Pinned: its area and faces.
      // (It was 298998.7638, from the kernel's fillet, whose contacts were up to 0.1 mm off and not alike on the part's two mirrored halves.
      // Then 298944.9063 (298944.9594 refined), a snapshot of our own earlier result, not a calculated value: the loose ends were cut along a line in the
      // round's own parameters, which took 27 mm2 too much off each, and the area jumped between 18 and 19 mm, where the round is
      // laid out differently. They're cut by a plane now. The strip of wall is the same in both.)
        Part p;
        if (open("fillet_guardrail_strip", p)) {
            const Build b = rebuild(p);
            check(b.ok, "guardrail: builds: " + b.error);
            if (b.ok) {
                GProp_GProps g; BRepGProp::SurfaceProperties(b.shape, g, 1e-10); // refined: the plain one moves when a blend only gets more sections
                check(std::abs(g.Mass() * 1e6 - 298999.6929) < 1e-2 && b.faces.size() == 28, "guardrail: area " + std::to_string(g.Mass() * 1e6) + " mm2 in " + std::to_string(b.faces.size()) + " faces, expected 298999.6929 in 28");
                int rounds = 0, tried = 0;
                const double worst = offBall(b, "fillet12/splitline7/splitline6/extrude2/side/e7/s2/s1 | ", 0.0081, rounds, tried);
                check(rounds == 9 && tried > 150 && worst < 1e-7, "guardrail: 9 faces, a ball touching both walls at every point, got " + std::to_string(rounds) + " faces, " + std::to_string(tried) + " points, worst " + std::to_string(worst * 1e6) + " um off");
            }
            // Too large for it: every other edge of the chain was still built, trimmed and repaired before the refusal, 25 s here
            // and over 3 minutes in the user's app. It takes about a second.
            if (Feature* f = feat(p, "fillet12")) {
                f->radius = 50;
                const auto from = std::chrono::steady_clock::now();
                const Build over = rebuild(p);
                const double took = std::chrono::duration<double>(std::chrono::steady_clock::now() - from).count();
                check(!over.ok && !over.error.empty(), "guardrail, radius 50: refused, saying why");
                check(took < 10, "guardrail, radius 50: refused without a long wait: " + std::to_string(took) + " s");
            }
        }
    }
    // Past a wall whose next face turns away (8 mm beside a chamfer, 10 mm between faces at 120 degrees), the round ends on
    // that face. Just over the wall's size it came out up to 2.4 mm3 off with no warning. The volumes are calculated: the
    // round's circle against the part's outline. Within: the kernel's resolution, 0.1 um, over the round's area.
    for (const auto& [file, sizes] : std::vector<std::pair<std::string, std::vector<std::pair<double, double>>>>{
             {"fillet_past_chamfered_wall", {{7.9992, 10285.3646}, {8, 10285.3096}, {8.0008, 10285.2547}, {8.008, 10284.7600}, {8.24, 10268.5865}, {12, 9956.5096}}},
             {"fillet_past_ridge_wall", {{17.318776025, 18891.6572}, {17.320508075688775, 18891.5927}, {17.322240126, 18891.5281}, {17.337828583764455, 18890.9473}, {17.840123318, 18871.9618}, {25.980762114, 18515.6471}}},
              // Top loops whose rounds meet over the whole top (the first two checked against the exact integral), and top
              // rounds that run down onto the rounds at the foot. The cut was up to 81 mm3 off on the last two, with no warning.
              {"fillet_loop_past_whole_top", {{10.01, 6634.3204}, {15, 4881.0314}}},
              {"fillet_loop_past_top_and_height", {{12, 2463.1259}}},
              {"fillet_boss_foot_then_top", {{2.5025, 10572.0201}, {3.75, 10652.1926}}},
              {"fillet_pocket_floor_then_rim", {{2.002, 17225.8461}, {3, 17253.9755}}}}) {
        Part p;
        if (!mine() || !open(file, p)) continue;
        for (Feature& f : p.features) if (f.kind == Kind::Fillet) for (const auto& [r, want] : sizes) {
            f.radius = r;
            solid(p, file + " at " + std::to_string(r), want, 0.02);
        }
    }
    // One ball over a face it takes whole: touching both sides and that face (a full round, one face), or just the sides (a
    // face fillet). Exact volumes, but for the tapered rib: that one is the ball's envelope summed apart from the code.
    for (const auto& [file, want] : std::vector<std::pair<std::string, double>>{{"full_round_rib", 765.6637}, {"full_round_tapered_rib", 1119.4824}, {"full_round_curved_rib", 1202.7017},
             {"full_round_tube_rim", 4810.8069}, {"full_round_slot_bottom", 4354.3363}, {"face_fillet_over_chamfer", 2292.6991}}) {
        Part p;
        if (!mine() || !open(file, p)) continue;
        solid(p, file, want, 0.001);
        const Build b = rebuild(p);
        int mine = 0;
        for (const FaceRec& r : b.faces) mine += r.feature == "r1";
        check(mine == 1, file + ": the round is one face, got " + std::to_string(mine));
        if (file != "face_fillet_over_chamfer") continue;
        if (Feature* r = feat(p, "r1")) r->radius = 1; // it doesn't reach past the chamfer's 2 mm
        const Build small = rebuild(p);
        check(!small.ok && !small.error.empty(), file + ": a radius too small to take the chamfer is refused, saying why");
    }
    // The same on open surfaces, whichever way they face: exact areas, the profile's length after the round times its depth.
    // They were left out, and with the surface alone in the part without a word: a face fillet lists faces, not edges.
    if (mine()) {
        const double pi = 3.14159265358979323846, side = std::sqrt(104.0) - 2, arc = 20 / side * 2 * std::atan2(10.0, 2.0);
        auto areaOf = [](const TopoDS_Shape& s) { GProp_GProps g; BRepGProp::SurfaceProperties(s, g, 1e-10); return g.Mass() * 1e6; };
        for (const auto& [name, want] : std::vector<std::pair<std::string, double>>{{"surface_face_corner", 20 * (16 + pi)}, {"surface_face_over_chamfer", 20 * (10 + 2.5 * pi)},
                 {"surface_round_u", 20 * (14 + 3 * pi)}, {"surface_round_tapered", 20 * (2 * side + arc)}})
            for (const std::string& way : {"", "_back"}) {
                Part p;
                if (!open(name + way, p)) continue;
                const Build b = rebuild(p);
                const double got = b.ok ? areaOf(b.shape) : 0;
                check(b.ok && std::abs(got - want) < 0.001, name + way + ": area " + std::to_string(got) + ", expected " + std::to_string(want) + " " + b.error);
            }
        // A full round, r 3, whose walls' end borders slant by `a` and `z` at their feet, 10 below: each side ends on its own border, and the cut goes
        // through the middle of the top's. `mixed` used to be notched, and came out differently from its mirror image `mixed_back`.
        for (const auto& [name, a, z] : std::vector<std::tuple<std::string, double, double>>{{"mixed", 6, -6}, {"mixed_back", -6, 6}, {"longer", 6, 0}, {"shorter", -6, 0}, {"both", 6, 6}}) {
            Part p;
            if (!open("surface_round_slant_" + name, p)) continue;
            const Build b = rebuild(p);
            const double mid = 20 + 0.15 * (a + z), want = 280 + 4.55 * (a + z) + 3 * (pi * mid + 2 * (20 - mid)), got = b.ok ? areaOf(b.shape) : 0;
            check(b.ok && std::abs(got - want) < 1e-4, "surface_round_slant_" + name + ": area " + std::to_string(got) + ", expected " + std::to_string(want) + " " + b.error);
        }
        // Faces of two separate surfaces: run on to the line they share, or cut there on the side both normals point to.
        const double wide = 20 * (8 + pi) + 260;
        for (const auto& [name, want] : std::vector<std::pair<std::string, double>>{{"sep_touch_00", 20 * (16 + pi)}, {"sep_touch_11", 20 * (16 + pi)}, {"sep_gap_00", 20 * (16 + pi)},
                 {"sep_gap_10", 20 * (16 + pi)}, {"sep_cross_00", 20 * (5 + pi)}, {"sep_cross_11", 20 * (16 + pi)}, {"sep_wider_gap", wide}, {"sep_wider_touch", wide},
                 {"sep_wider_cross", wide}, {"sep_shifted_gap", 400 + 15 * (pi - 4)}, {"sep_tube_on", 80 * pi + 9 * pi + 4 * pi * (1.5 * pi + 2)},
                 {"sep_tube_through_1", 20 * pi + 9 * pi + 4 * pi * (1.5 * pi + 2)}, {"sep_tube_in_tube", 168.0306}}) {
            Part p;
            if (!open("surface_" + name, p)) continue;
            const Build b = rebuild(p);
            const double got = b.ok ? areaOf(b.shape) : 0;
            int shells = 0;
            for (TopExp_Explorer x(b.shape, TopAbs_SHELL); b.ok && x.More(); x.Next()) ++shells;
            check(b.ok && std::abs(got - want) < 0.001 && shells == 1, "surface_" + name + ": one surface, area " + std::to_string(got) + ", expected " + std::to_string(want) + " " + b.error);
        }
        // A wall of several faces against a plate, r 2: g is what a mitre takes from each round there or adds to it, over r * r.
        // Then walls that are part of a circle: the plate is cut straight on from their ends, or to where those meet.
        const double g = pi / 2 - 1, in = 224 + 20 * pi - 8 * g, out = 212 + 20 * pi + 8 * g, flat = 125 + 25 * pi / 4;
        // chain_flat_round_off: the wall ends on the plate's border, 5 from its axis, and leans in there. The round goes on along that border, at a
        // radius p by the angle acos(5 / p) from the wall's end: so much more round, less the plate from 5 to 7 under it.
        double onRound = 0;
        for (int i = 0; i < 4000; ++i) { const double p = 7 - 2 * std::sin(pi / 2 * (i + 0.5) / 4000); onRound += p * std::acos(5 / p) * pi / 4000; }
        const double onPlate = 24.5 * std::acos(5.0 / 7) - 2.5 * std::sqrt(24);
        for (const auto& [name, want] : std::vector<std::pair<std::string, double>>{{"sep_two_walls", 685 + 10 * pi + 4 - pi}, {"chain_L_touch", in}, {"chain_L_gap", in}, {"chain_L_mixed", in},
                 {"chain_L_cross_0", in}, {"chain_L_cross_1", out}, {"chain_L_outer_touch", out}, {"chain_L_outer_gap", out}, {"chain_square_tube_on", 356 + 40 * pi - 32 * g},
                 {"chain_square_tube_off", 356 + 40 * pi - 32 * g}, {"chain_flat_round_off", 266 - flat - 20 - 6 * pi + 10 * pi + pi * (3.5 * pi - 2) + 8 * (10 + 2.5 * pi) + onRound - onPlate},
                 {"chain_flat_round_gap", flat - 20 - 4 * pi + 10 * pi + pi * (1.5 * pi + 2) + 8 * (10 + 2.5 * pi)}, {"chain_arc_half", 120 + 4.5 * pi + 2 * pi * (1.5 * pi + 2) + 40 * pi},
                 {"chain_arc_half_through", 120 + 4.5 * pi + 2 * pi * (1.5 * pi + 2) + 40 * pi}, {"chain_arc_three_quarters", 25 + 6.75 * pi + 3 * pi * (1.5 * pi + 2) + 60 * pi}}) {
            Part p;
            if (!open("surface_" + name, p)) continue;
            const Build b = rebuild(p);
            const double got = b.ok ? areaOf(b.shape) : 0;
            check(b.ok && std::abs(got - want) < 0.001, "surface_" + name + ": area " + std::to_string(got) + ", expected " + std::to_string(want) + " " + b.error);
        }
        // A surface against a solid: the solid stays as it was, and the surface and its round end on it.
        const double round = 704 + 40 * pi + 32 * g, tube = 900 - 49 * pi + 4 * pi * (3.5 * pi - 2);
        for (const auto& [name, solid, want] : std::vector<std::tuple<std::string, double, double>>{{"box_on", 1000, 600 + round}, {"box_through", 1500, 800 + round}, {"box_above", 900, 560 + round},
                 {"cylinder_through", 375 * pi, 200 * pi + tube}, {"box_beside", 1000, 680 + 10 * pi}, {"box_one_side", 1500, 1580 + 10 * pi},
                 {"in_hole", 4500, 2400 + 36 + 40 * pi - 32 * g}}) {
            Part p;
            if (!open("surface_solid_" + name, p)) continue;
            const Build b = rebuild(p);
            Part bare = p; // the same without the fillet: the solid's faces keep their names and sizes
            bare.features.pop_back();
            auto named = [&](const Build& of) {
                std::string all;
                for (TopExp_Explorer x(of.shape, TopAbs_SOLID); of.ok && x.More(); x.Next()) {
                    TopTools_IndexedMapOfShape its;
                    TopExp::MapShapes(x.Current(), TopAbs_FACE, its);
                    std::multiset<std::string> names;
                    for (const FaceRec& r : of.faces) if (its.Contains(r.face)) names.insert(r.id + "=" + r.root + " " + std::to_string(areaOf(r.face)) + ", ");
                    for (const std::string& n : names) all += n;
                    all += std::to_string(its.Extent()) + " faces; ";
                }
                return all;
            };
            const std::string before = named(rebuild(bare)), after = named(b);
            check(!before.empty() && before == after, "surface_solid_" + name + ": the solid's faces were " + before + "now " + after);
            double solids = 0;
            for (TopExp_Explorer x(b.shape, TopAbs_SOLID); b.ok && x.More(); x.Next()) { GProp_GProps v; BRepGProp::VolumeProperties(x.Current(), v); solids += v.Mass() * 1e9; }
            const double got = b.ok ? areaOf(b.shape) : 0;
            check(b.ok && std::abs(solids - solid) < 0.001 && std::abs(got - want) < 0.001, "surface_solid_" + name + ": solid " + std::to_string(solids) + ", all faces " + std::to_string(got) + ", expected " + std::to_string(want) + " " + b.error);
        }
        for (const std::string name : {"box_inside", "box_inside_gap", "box_inside_one"}) {
            Part p; // the plate is in the material: the fillet would be too
            if (open("surface_solid_" + name, p)) { const Build b = rebuild(p); check(!b.ok && b.error.find("inside the solid") != std::string::npos, "surface_solid_" + name + ": refused, saying why: " + b.error); }
        }
        {
            Part p; // too far off the plate for the ball to touch it
            if (open("surface_solid_box_too_high", p)) { const Build b = rebuild(p); check(!b.ok && b.error.find("past the solid's face") != std::string::npos, "surface_solid_box_too_high: refused, saying why: " + b.error); }
        }
        for (const auto& [name, want] : std::vector<std::pair<std::string, double>>{{"fillet_stack_open_chamfer", 2389.7770}, {"fillet_stack_open_top5_then_up5", 2403.3185}, {"fillet_stack_open_top5_then_up2", 2430.0235}, {"fillet_stack_open_top3_then_up2", 2491.7423},
                 {"fillet_stack_open_top2_then_up5", 2495.9947}, {"fillet_stack_open_top2_then_up8", 2465.9416}, {"fillet_stack_open_top5_then_up8", 2381.3637},
                 {"fillet_stack_sheet_up5_two5", 2403.3185}, {"fillet_stack_sheet_neigh5_2", 2467.2712}, {"fillet_stack_sheet_c5_three5", 2382.0531}}) { // fillets on fillets, on three open faces round a corner
            Part q;
            if (!open(name, q)) continue;
            const Build b = rebuild(q);
            const double got = b.ok ? areaOf(b.shape) : 0;
            check(b.ok && std::abs(got - want) < 0.001, name + ": area " + std::to_string(got) + ", expected " + std::to_string(want) + " " + b.error);
        }
        Part p; // beside a solid, which stays as it is
        if (open("surface_round_beside_solid", p)) {
            const Build b = rebuild(p);
            double solids = 0;
            for (TopExp_Explorer x(b.shape, TopAbs_SOLID); b.ok && x.More(); x.Next()) { GProp_GProps g; BRepGProp::VolumeProperties(x.Current(), g); solids += g.Mass() * 1e9; }
            double all = b.ok ? areaOf(b.shape) : 0;
            check(b.ok && std::abs(solids - 2000) < 0.001 && std::abs(all - 1000 - 20 * (14 + 3 * pi)) < 0.001,
                  "surface_round_beside_solid: solid " + std::to_string(solids) + ", area " + std::to_string(all) + " " + b.error);
        }
    }
    // A fillet round a bend of radius 4, below, at and a hair past that radius. Level top, an open sheet: the area by formula
    // (strips, a torus piece, past 4 cut off at the bend's axis). Slanted top, a solid: the volume every ball inside it reaches,
    // integrated apart from the code. Each with a closed game mesh: at 3.9999
    // the corner's face got no triangles, and at 4.0006 its two shortest sides, under a micron, tore it open.
    if (mine()) {
        auto areaOf = [](const TopoDS_Shape& s) { GProp_GProps g; BRepGProp::SurfaceProperties(s, g, 1e-10); return g.Mass() * 1e6; };
        Part level, slant;
        if (open("surface_level_bend", level)) if (Feature* f = feat(level, "b1")) for (const auto& [r, want] : std::vector<std::pair<double, double>>{{1, 1251.696438}, {3, 1209.360144}, {3.9999, 1187.860538}, {4, 1187.858377}, {4.00000001, 1187.858377}, {4.0001, 1187.856216}, {4.0006, 1187.845409}, {4.5, 1177.024033}, {6, 1144.179377}}) {
            f->radius = r;
            const Out o = make(level);
            const Build& b = o.b;
            check(o.m.ok && o.c.closed() && o.c.nonManifoldEdges == 0 && o.c.flippedEdges == 0, "surface_level_bend at " + std::to_string(r) + ": a whole game mesh, open " + std::to_string(o.c.openEdges));
            const double got = b.ok ? areaOf(b.shape) : 0;
            check(b.ok && std::abs(got - want) < 0.001, "surface_level_bend at " + std::to_string(r) + ": area " + std::to_string(got) + ", expected " + std::to_string(want) + " " + b.error);
        }
        if (open("fillet_slanted_bend", slant)) if (Feature* f = feat(slant, "b1")) for (const auto& [r, want] : std::vector<std::pair<double, double>>{{1, 12244.35474}, {3, 12196.40177}, {3.9999, 12154.74158}, {4, 12154.73683}, {4.0001, 12154.73209}, {4.0003, 12154.72259},
                 {4.05, 12152.34734}, {4.2, 12145.00461}, {4.5, 12129.53663}, {5, 12101.44815}}) { // past 4, from the ball's height over each point
            f->radius = r;
            solid(slant, "fillet_slanted_bend at " + std::to_string(r), want, 0.001);
        }
    }
    // A wall that steps back part-way along an edge that runs dead straight on: each side of the step is its own round, and both end
    // on the step. Expected: the section between the two walls and a rolling ball times its length on each side of the step (round an
    // axis: by its moment; where the step slants: less the same moment), worked out apart from the code. "face": the step is a face
    // of the sheet, which gets the crescent between the two rounds; "open": it is a gap.
    if (mine()) {
        auto areaOf = [](const TopoDS_Shape& s) { GProp_GProps g; BRepGProp::SurfaceProperties(s, g, 1e-10); return g.Mass() * 1e6; };
        struct Case { const char* file; bool sheet; double at2, at6, at12; };
        for (const Case& c : {Case{"fillet_wall_steps_back", false, 30562.354411, 30741.189698, 31344.758791}, Case{"fillet_wall_steps_back_ridge", false, 20997.674974, 20739.074765, 19866.299062},
                 Case{"fillet_wall_steps_back_slanted", false, 30638.427567, 30817.626453, 31423.838632}, Case{"fillet_wall_steps_back_boss", false, 20048.238298, 20502.228015, 22248.087862},
                 Case{"fillet_wall_steps_back_ring", false, 43890.195616, 44506.981860, 46899.255336}, Case{"surface_wall_steps_back_open", true, 1591.688662, 1546.979840, 1479.916608},
                 Case{"surface_wall_steps_back_face", true, 1631.947595, 1589.310240, 1529.238205}, Case{"surface_wall_steps_back_ridge_open", true, 1853.660048, 1789.009996, 1692.034918},
                 Case{"surface_wall_steps_back_ridge_face", true, 2034.462699, 1976.233853, 1900.930346}}) {
            Part p;
            if (!open(c.file, p)) continue;
            Feature* const f = feat(p, "b1");
            check(f != nullptr, std::string(c.file) + ": has b1");
            if (!f) continue;
            for (const auto& [r, want] : {std::pair{2.0, c.at2}, std::pair{6.0, c.at6}, std::pair{12.0, c.at12}}) {
                f->radius = r;
                const std::string name = std::string(c.file) + " at " + std::to_string(r);
                if (!c.sheet) { solid(p, name, want, 0.001); continue; }
                const Build b = rebuild(p);
                const double got = b.ok ? areaOf(b.shape) : 0;
                check(b.ok && warned(b).empty() && std::abs(got - want) < 0.001, name + ": area " + std::to_string(got) + " mm2, expected " + std::to_string(want) + " " + b.error + warned(b));
            }
            // The chamfer of 3 mm on the same edges, where its section is a plain triangle.
            const double cut = std::string(c.file) == "fillet_wall_steps_back" ? 30716.909103 : std::string(c.file) == "fillet_wall_steps_back_ridge" ? 20850.893306 : std::string(c.file) == "surface_wall_steps_back_open" ? 1558.277011 : 0;
            if (cut == 0) continue;
            f->kind = Kind::Chamfer;
            f->radius = 3;
            if (!c.sheet) { solid(p, std::string(c.file) + ", chamfer 3", cut, 0.001); continue; }
            const Build b = rebuild(p);
            const double got = b.ok ? areaOf(b.shape) : 0;
            check(b.ok && std::abs(got - cut) < 0.001, std::string(c.file) + ", chamfer 3: area " + std::to_string(got) + " mm2, expected " + std::to_string(cut) + " " + b.error);
        }
    }
    // Two fillets meeting at a point from which several edges go on unrounded: the line they share ends on a face between them, or one goes
    // on along the other's wall. Expected: the part cut by planes all round each fillet, carried on to the limit (volume, or area where it
    // is a sheet), worked out apart from the code. "shallow": two walls 15 degrees apart, where a contact passes 6 microns from that point.
    // "groove": a hollow edge among the ridges. "opening", "half open": faces missing there. "covered": one fillet over the other's contact.
    if (mine()) {
        auto areaOf = [](const TopoDS_Shape& s) { GProp_GProps g; BRepGProp::SurfaceProperties(s, g, 1e-10); return g.Mass() * 1e6; };
        struct Case { const char* file; const char* feature; std::vector<std::pair<double, double>> sizes; };
        for (const Case& c : {Case{"fillet_corner_edges_go_on", "b1", {{1, 9357.091739}, {3, 9352.115357}, {5, 9342.270072}}},
                 Case{"fillet_corner_edges_go_on_hollow", "b1", {{1, 249886.474937}, {3, 249895.124727}}},
                 Case{"fillet_corner_edges_go_on_shallow", "b1", {{0.3, 11647.987847}, {0.6692756198145309, 11647.508692}, {1, 11646.771394}, {3, 11636.186479}}},
                 Case{"fillet_corner_edges_go_on_groove", "b1", {{0.5, 11985.405150}, {1, 11981.061545}, {2, 11964.106542}}},
                 Case{"surface_corner_edges_go_on", "b1", {{0.5, 1003.136151}, {1, 1002.709907}, {2, 1001.765932}}},
                 Case{"surface_corner_edges_go_on_opening", "b1", {{0.4, 1332.469404}, {1, 1332.028793}, {2, 1331.230037}}},
                 Case{"surface_corner_edges_go_on_covered", "b1", {{0.4, 1505.020141}, {1, 1503.390037}, {2, 1500.483244}}},
                 Case{"surface_corner_edges_go_on_half_open", "b1", {{0.4, 1047.215431}, {1, 1046.997257}, {2, 1046.577337}}},
                 // the user's guardrail, 16.2 as they had it: four edges of a mitred sweep, each losing 2 r tan(pi / 8) - r pi / 4 of width along the path
                 Case{"surface_guardrail_mitred_corners", "fillet2", {{1, 151982.430582}, {8, 151532.083761}, {16.2, 151004.534628}, {17, 150953.066420}}}}) {
            Part p;
            if (!open(c.file, p)) continue;
            Feature* const f = feat(p, c.feature);
            check(f != nullptr, std::string(c.file) + ": has " + c.feature);
            for (const auto& [r, want] : f ? c.sizes : std::vector<std::pair<double, double>>{}) {
                f->radius = r;
                const std::string name = std::string(c.file) + " at " + std::to_string(r);
                if (std::string(c.file).rfind("surface", 0) != 0) { solid(p, name, want, 0.001); continue; }
                const Build b = rebuild(p);
                const double got = b.ok ? areaOf(b.shape) : 0;
                check(b.ok && warned(b).empty() && std::abs(got - want) < 0.001, name + ": area " + std::to_string(got) + " mm2, expected " + std::to_string(want) + " " + b.error + warned(b));
            }
        }
    }
    if (mine()) { // the user's cement block, whose fillet1 (80 mm) runs past walls stepping back 3 degrees: the material it adds, from its sections as above
        Part p;
        if (open("fillet_cement_block", p)) if (Feature* f = feat(p, "fillet1")) {
            // Both measured from one point: the block's own skin, before any fillet, is open by 0.009 mm2, so its volume moves with the point, by 2 mm3 over 250 mm.
            auto volume = [](const TopoDS_Shape& s) { GProp_GProps g; for (TopExp_Explorer x(s, TopAbs_FACE); x.More(); x.Next()) { BRepGProp_Face face(TopoDS::Face(x.Current())); BRepGProp_Domain border(TopoDS::Face(x.Current())); g.Add(BRepGProp_Vinert(face, border, gp_Pnt(0, 0, 0), 1e-10)); } return g.Mass() * 1e9; };
            solid(p, "cement block", 0, 0);
            const Build full = rebuild(p);
            f->suppressed = true;
            const Build b = rebuild(p);
            check(b.ok, "cement block without the fillet: builds: " + b.error);
            const double added = full.ok && b.ok ? volume(full.shape) - volume(b.shape) : 0;
            check(std::abs(added - 383141.0059) < 0.01, "cement block: fillet1 adds " + std::to_string(added) + " mm3, expected 383141.0059");
        }
    }
    if (mine()) { // work split over the cores: all of it done, the first failure by number thrown, a hardware fault told
        std::vector<int> done(200, 0);
        check(sideBySide(done.size(), [&](size_t i) { ++done[i]; }) && std::count(done.begin(), done.end(), 1) == 200, "side by side: each job runs once");
        std::string said;
        try { sideBySide(50, [](size_t i) { if (i == 7 || i == 31) throw std::runtime_error(std::to_string(i)); }); } catch (const std::exception& e) { said = e.what(); }
        check(said == "7", "side by side: the first failure by number is thrown, got " + said);
        check(!sideBySide(20, [](size_t i) { if (i == 11) *(volatile int*)nullptr = 1; }), "side by side: a hardware fault in one doesn't end the program");
    }
    for (const char* file : {"surface_narrow_guardrail", "surface_narrow_guardrail_halves"}) { // built over and over, the same to the last digit: which core did what may not show
        Part p;
        if (!mine() || !open(file, p)) continue;
        const std::string first = everyDigit(rebuild(p));
        int others = 0;
        for (int i = 0; i < 7; ++i) others += everyDigit(rebuild(p)) != first;
        check(others == 0, std::string(file) + ": built 8 times, " + std::to_string(others) + " came out different");
    }
    // The user's guardrail, whose wall bends at radius 24: 14, 16, 20 and 24 were refused, and its area jumped by 40 mm2 between 18 and 19.
    // As they had it later, with bends of 24.2 and 24.1: every size from 24.2 to 29.6 was refused. And within 0.002 below
    // a bend's own size and 0.0001 above it, where its last digits decided where the ball touches.
    for (const auto& [file, sizes] : std::vector<std::pair<std::string, std::vector<double>>>{{"fillet_guardrail_strip", {12, 14, 16, 18, 19, 20, 23, 23.9985, 23.9999, 24, 24.0001, 24.00012, 24.2, 24.5, 27, 29.5, 31}},
             {"surface_guardrail_past_bend", {23, 24.0983, 24.0999, 24.1, 24.1001, 24.15, 24.2, 24.5, 25, 27, 29, 29.6, 29.7, 31}}}) {
        Part p;
        if (!mine() || !open(file, p)) continue;
        if (Feature* f = feat(p, "fillet12")) {
            RebuildCache cache;
            double was = 0, at = 0; // it loses 101.4 mm2 per mm at 12, 102.5 at 35.9
            for (const double r : sizes) {
                f->radius = r;
                const Build b = rebuild(p, &cache);
                const std::string name = file + " at " + std::to_string(r);
                check(b.ok, name + ": builds: " + b.error);
                if (!b.ok) continue;
                GProp_GProps g; BRepGProp::SurfaceProperties(b.shape, g, 1e-7);
                const double area = g.Mass() * 1e6, loss = at ? (was - area) / (r - at) : 101.5;
                if (at && r - at < 0.01) check(std::abs(was - area - 101.8 * (r - at)) < 0.01, name + ": its area goes on evenly from " + std::to_string(at) + ", off by " + std::to_string(was - area - 101.8 * (r - at)) + " mm2"); // too small a step to divide by
                else check(loss > 101 && loss < 102.6, name + ": its area goes down evenly with the size, by " + std::to_string(loss) + " mm2 per mm");
                was = area; at = r;
                int rounds = 0, tried = 0;
                const double worst = offBall(b, "fillet12/splitline7/splitline6/extrude2/side/e7/s2/s1 | ", r / 1000, rounds, tried);
                check(rounds > 0 && tried > 0 && worst < 1e-7, name + ": one ball touches both walls, off by " + std::to_string(worst * 1e6) + " um at most, in " + std::to_string(tried) + " places");
            }
        }
    }
    // Blends so large that they meet over a face with edges that aren't blended (it goes, and the line they share ends on the
    // wall there), or over a boss narrower than they are; and a pocket's rim whose corners are past the plate's border.
    // Volumes and areas integrated from the outline at each depth.
    for (const auto& [file, want] : std::vector<std::pair<std::string, double>>{{"fillet_over_top_one_open_side", 28178.4527}, {"chamfer_over_top_one_open_side", 24866.6667}, {"fillet_over_top_past_far_edge", 24778.9603},
             {"fillet_over_top_two_open_sides", 21800.6274}, {"fillet_over_top_opposite_sides", 28442.9009}, {"fillet_wider_than_boss", 13560.8363}, {"chamfer_wider_than_boss", 12956.6667},
             {"fillet_rim_corner_past_plate", 10031.7170}, {"chamfer_rim_corner_past_plate", 10538.0514}, {"chamfer_end_past_after_edge_cut", 7513.5514}, {"fillet_rim_corner_on_next_wall", 9347.5184},
             {"fillet_wider_than_l_arm", 11548.4043}, {"fillet_rim_corner_on_border", 8436.8977},
             {"fillet_higher_than_pad", 14215.2535}, {"fillet_higher_than_pad_all_round", 13805.4225}, {"fillet_as_high_as_rounded_pad", 13819.6899}, {"fillet_higher_than_rounded_pad", 13669.8475},
             {"chamfer_higher_than_pad_all_round", 13146.6667}, {"fillet_just_over_flush_pad", 15785.3123}, {"fillet_ends_on_equal_fillet", 8523.8604}, {"chamfer_ends_on_larger_fillet", 8499.5566}, {"fillet_ends_on_smaller_fillet", 8430.5682}, {"fillet_round_a_plate_corner", 5538.7967}, {"fillet_higher_than_flush_pad", 15692.0891}, {"chamfer_higher_than_flush_pad_both_sides", 14600.0000}}) {
        Part p;
        if (mine() && open(file, p)) solid(p, file, want, 0.001);
    }
    // A pad 5 high with 5 mm rounds on a plate that turns from flat to an arc under its rounded corners, where the contact dips
    // under the plate. The value: volumes at 4.4 to 4.9, which built before, carried on to 5.
    // And 1 um under the pad's height: a strip of wall 1 um high stays, though the part says its edges are only right to 5 um.
    for (const auto& [file, want] : std::vector<std::pair<std::string, double>>{{"fillet_pad_on_curving_plate", 68143.9726}, {"fillet_just_under_pad_height", 68144.9896}, {"fillet_just_over_pad_height", 68142.9553}}) if (Part p; mine() && open(file, p)) {
        solid(p, file, 0, 0);
        GProp_GProps g; // as finely as --volume, which the value was carried on from: the usual measure is 0.01 mm3 off here
        if (const Build b = rebuild(p); b.ok) BRepGProp::VolumeProperties(b.shape, g, 1e-10);
        check(std::abs(g.Mass() * 1e9 - want) <= 0.01, file + ": volume " + std::to_string(g.Mass() * 1e9) + " mm3, expected " + std::to_string(want));
    }
    // Higher than the pad on that same part, over a plate of several faces: no value of its own to hold it to, so only that it builds, valid and in one piece.
    if (Part p; mine() && open("fillet_higher_than_pad_on_curving_plate", p)) solid(p, "fillet_higher_than_pad_on_curving_plate", 0, 0);
    // Two rounds of different sizes on that part, front and back: they don't touch, so the value is halfway between the volumes with
    // both at the one size and both at the other. The second was refused once the first was past the pad's height: its walls were
    // still the ones from before the cuts, and which face was beyond them came out by chance.
    for (const auto& [file, want] : std::vector<std::pair<std::string, double>>{{"fillet_past_pad_front_only", 66962.5193}, {"fillet_past_pad_back_only", 68092.6055}, {"fillet_past_pad_front_under_it_back", 67927.8955}}) if (Part p; mine() && open(file, p)) {
        solid(p, file, 0, 0);
        GProp_GProps g;
        if (const Build b = rebuild(p); b.ok) BRepGProp::VolumeProperties(b.shape, g, 1e-10);
        check(std::abs(g.Mass() * 1e9 - want) <= 0.01, file + ": volume " + std::to_string(g.Mass() * 1e9) + " mm3, expected " + std::to_string(want));
    }
    // A blend 0.07 to 0.15 um off a wall's height: the kernel moved a crossing that near an edge's end onto the end, or lost it, and
    // it was refused there though not a little nearer or further. The values are on the line between the sizes 0.3 um either side.
    // But the three 0.1 um off: that near is the same place, so the contact is level with the border, up to 0.05 mm3 from that line.
    for (const auto& [file, want] : std::vector<std::pair<std::string, double>>{{"blend_hair_under_wall_height", 8142.6860}, {"blend_hair_over_wall_height", 8142.6475}, {"blend_hair_over_wall_height_three_edges", 7782.6246}, {"fillet_hair_under_pad_on_curving_plate", 69406.1457}, {"fillet_hair_under_pad_4_99988", 69406.1408}, {"fillet_level_by_a_rounding_error", 68143.9091}, {"fillet_hair_under_pad_4_9999", 68144.0150}, {"fillet_hair_under_pad_both_4_9999", 68144.0370}, {"fillet_hair_under_pad_4_99994", 69406.1114}, {"fillet_hair_over_pad_on_curving_plate", 69406.0477}, {"fillet_hair_more_over_pad_on_curving_plate", 69406.0183}}) if (Part p; mine() && open(file, p)) {
        const Build b = rebuild(p);
        GProp_GProps g;
        if (b.ok) BRepGProp::VolumeProperties(b.shape, g, 1e-10);
        check(b.ok && BRepCheck_Analyzer(b.shape).IsValid(), file + ": builds and is valid" + (b.error.empty() ? "" : ": " + b.error));
        check(std::abs(g.Mass() * 1e9 - want) <= 0.01, file + ": volume " + std::to_string(g.Mass() * 1e9) + " mm3, expected " + std::to_string(want));
    }
    // Rounds of 14 mm on both sides of the user's pad: closed and meshed too (its volume: padBothSides).
    if (Part p; mine() && open("fillet_wide_on_both_sides", p)) solid(p, "fillet_wide_on_both_sides", 0, 0);
    // An uneven round whose end passes the seam between a pad top's flat and curving parts (the kernel found no crossing there), and one
    // as long as its wall. The same part at 9.6 by 4.6 has 70367.3713 mm3; two 5 mm edges each add (1 - pi / 4) a b times 5 mm.
    for (const auto& [file, a, b] : std::vector<std::tuple<std::string, double, double>>{{"uneven_fillet_past_seam", 9.6, 5.5}, {"uneven_fillet_whole_wall", 14.5, 5.5}}) if (Part p; mine() && open(file, p)) {
        solid(p, file, 0, 0);
        const double want = 70367.3713 + 10 * (1 - M_PI / 4) * (a * b - 9.6 * 4.6);
        GProp_GProps g;
        if (const Build r = rebuild(p); r.ok) BRepGProp::VolumeProperties(r.shape, g, 1e-10);
        check(std::abs(g.Mass() * 1e9 - want) <= 0.01, file + ": volume " + std::to_string(g.Mass() * 1e9) + " mm3, expected " + std::to_string(want));
    }
    // Where one wall runs on into the next, both blends end in one place: every edge of a blend lies on it to 0.1 um, whatever it says
    // of itself (at 5.5 mm the two blends were 69 um apart there and their edge 1.9 um off, and from 5.6 mm it was refused).
    for (const char* file : {"fillet_past_pad_5_02_on_curving_plate", "fillet_past_pad_5_5_on_curving_plate", "fillet_past_pad_6_on_curving_plate", "fillet_past_pad_7_on_curving_plate"}) if (Part p; mine() && open(file, p)) {
        solid(p, file, 0, 0);
        const Build b = rebuild(p);
        double most = 0;
        int blends = 0;
        if (b.ok) for (const FaceRec& r : b.faces) if (r.root.rfind("fillet9/", 0) == 0 || r.root.rfind("fillet10/", 0) == 0) for (TopExp_Explorer y(r.face, TopAbs_EDGE); y.More(); y.Next()) {
            ++blends;
            const TopoDS_Edge e = TopoDS::Edge(y.Current());
            double f0, l0, f1, l1;
            TopLoc_Location at;
            const Handle(Geom_Surface) S = BRep_Tool::Surface(r.face, at);
            const Handle(Geom2d_Curve) on = BRep_Tool::CurveOnSurface(e, r.face, f0, l0);
            const Handle(Geom_Curve) c = BRep_Tool::Curve(e, f1, l1);
            if (BRep_Tool::Degenerated(e) || on.IsNull() || c.IsNull()) continue;
            for (int i = 0; i <= 200; ++i) { const gp_Pnt2d q = on->Value(f0 + (l0 - f0) * i / 200); most = std::max(most, S->Value(q.X(), q.Y()).Transformed(at.Transformation()).Distance(c->Value(f1 + (l1 - f1) * i / 200))); }
        }
        check(blends > 0 && most <= Precision::Confusion(), std::string(file) + ": an edge is " + std::to_string(most * 1e6) + " um off its blend " + b.error);
    }
    // They leave a corner nearly level with the rim there: that isn't crossing it (the seam was up to 0.1 um open, 0.0036 mm3).
    for (const auto& [file, want] : std::vector<std::pair<std::string, double>>{{"fillet_leaves_rim_level", 10191.534703}, {"fillet_leaves_slanted_rim_level", 8867.702697}}) if (Part p; mine() && open(file, p)) solid(p, file, want, 0.0003);
    for (const auto& [file, want] : std::vector<std::pair<std::string, double>>{{"surface_fillet_over_top_open_side", 4187.9814}, {"surface_chamfer_over_top_open_side", 3808.5281}, {"surface_fillet_over_top_past_far_edge", 3301.5793},
             {"surface_fillet_over_top_opposite_sides", 3316.6426}, {"surface_fillet_over_top_two_open_sides", 4264.9448},
             {"surface_fillet_higher_than_pad", 2800.1604}, {"surface_fillet_higher_than_rounded_pad", 2774.4013}, {"surface_chamfer_higher_than_pad", 2934.7056}, {"surface_fillet_higher_than_flush_pad", 3084.7648},
             {"surface_fillet_higher_than_open_pad", 2300.1604}, {"surface_chamfer_higher_than_open_pad_both_sides", 2165.6854},
             // A face stands across one side only of the end, or one on each that don't meet: the blend ends free and the face stays whole.
             {"surface_flap_leaning_back", 262.1266}, {"surface_flap_leaning_out", 262.1266}, {"surface_flap_under_blend", 262.1266}, {"surface_flap_level_other_wall", 241.4159},
             {"surface_flaps_on_both_walls", 332.8373}, {"surface_flap_chamfer", 258.9949},
             // An edge in pieces is one edge, wherever its contact leaves the sheet (before: 4 mm left sharp, without a word).
             {"surface_chain_pieces_before_start", 427.7186}, {"surface_chain_equal_pieces", 456.7256}, {"surface_chain_pieces_chamfer", 424.0429},
             {"surface_bend_slant_end", 754.5781}, {"surface_bend_slant_start", 802.1897}, {"surface_bend_slant_at_joint", 800.3872}, {"surface_bend_slant_both", 405.2295}, {"surface_bend_slant_both_chamfer", 263.6193}, {"fillet_wall_changes_past_edge_end_open", 2865.2506}}) {
        Part p;
        if (!mine() || !open(file, p)) continue;
        const Build b = rebuild(p);
        GProp_GProps g;
        if (b.ok) BRepGProp::SurfaceProperties(b.shape, g, 1e-10);
        check(b.ok && std::abs(g.Mass() * 1e6 - want) < 0.001, file + ": area " + std::to_string(g.Mass() * 1e6) + ", expected " + std::to_string(want) + " " + b.error);
    }
    // The first fillet splits the top in two, and the second one's edge is on the far piece: both keep the face's root, so it's found.
    if (Part p; mine() && open("fillet_after_face_split", p)) solid(p, "fillet_after_face_split", 7823.1674, 0.001);
    // Fillets that no ball fits at a corner of three: they run into each other to one point (the cut method agreed, but for the
    // boss: it swapped the two sizes on the corner arcs; that one is calculated). A boss past its plate's border, its hollow
    // round stopping there (integrated). Sizes a hair from the wall's own: 0.1 um either way fell between two rules. And a
    // hollow whose size is both its walls'.
    for (const auto& [file, want] : std::vector<std::pair<std::string, double>>{{"fillet_uneven_corner", 5916.6194}, {"fillet_uneven_corner_doubling_back", 5972.9984}, {"fillet_uneven_boss_and_base", 10571.6007},
             {"fillet_uneven_pocket", 16114.3938}, {"fillet_boss_past_plate", 38085.5306}, {"fillet_boss_past_plate_height", 38432.9089}, {"fillet_both_walls_whole", 68755.5212},
             {"fillet_boss_flush_past_plate", 38756.7087}, {"fillet_boss_over_notch", 33533.4109}}) { // its foot starts past the plate's border
        Part p;
        if (mine() && open(file, p)) solid(p, file, want, 0.001);
    }
    // A pocket's rim whose round is wider than the ledge on two sides, or on all four but by unequal amounts: at each corner
    // one blend goes on along the other's wall up to its edge. Volumes calculated: the round's width at each height, cut by
    // the block's sides.
    for (const auto& [file, sizes] : std::vector<std::pair<std::string, std::vector<std::pair<double, double>>>>{{"fillet_rim_over_one_wall", {{10.01, 14577.2045}, {10.5, 14405.9050}, {11, 14220.4341}, {11.5, 14024.6337}}},
             {"fillet_rim_over_both_walls", {{10.5, 13055.9050}, {11, 12870.5478}, {11.5, 12675.5043}}}}) {
        Part p;
        if (!mine() || !open(file, p)) continue;
        for (Feature& f : p.features) if (f.kind == Kind::Fillet) for (const auto& [r, want] : sizes) {
            f.radius = r;
            solid(p, file + " at " + std::to_string(r), want, 0.001);
        }
    }
    // Between flat walls a round takes a volume that goes as its size squared along an edge and cubed at a corner, and nothing
    // else, until it passes a wall. So three sizes tell the part's volume with no round at all, and every other size's.
    for (const auto& [file, plain, base, others] : std::vector<std::tuple<std::string, double, std::array<double, 3>, std::vector<double>>>{{"fillet_rim_over_one_wall", 16080, {1, 4, 9}, {2, 6, 9.9}},
             {"fillet_box_all_edges", 9600, {0.5, 3, 7}, {1, 2, 5}}, {"fillet_pocket_hollows_by_size", 16080, {0.5, 2.5, 4.9}, {1, 2, 4}}, {"fillet_notch_two_top_edges", 8400, {1, 4, 9}, {2, 6, 9.9}}}) {
        Part p;
        if (!mine() || !open(file, p)) continue;
        auto at = [&](double r) { for (Feature& f : p.features) if (f.kind == Kind::Fillet) f.radius = r; return solid(p, file + " at " + std::to_string(r), 0, 0); };
        const double x = base[0], y = base[1], z = base[2], vx = at(x), vy = at(y), vz = at(z);
        const double c11 = y * y - x * x, c12 = y * y * y - x * x * x, c21 = z * z - x * x, c22 = z * z * z - x * x * x, det = c11 * c22 - c12 * c21;
        const double edges = ((vy - vx) * c22 - c12 * (vz - vx)) / det, corners = (c11 * (vz - vx) - (vy - vx) * c21) / det, none = vx - edges * x * x - corners * x * x * x;
        check(std::abs(none - plain) <= 0.001, file + ": three sizes tell the volume with no round: " + std::to_string(none) + ", expected " + std::to_string(plain));
        for (double r : others) if (const double v = at(r), want = none + edges * r * r + corners * r * r * r; std::abs(v - want) > 0.001) check(false, file + " at " + std::to_string(r) + ": volume " + std::to_string(v) + ", the other sizes say " + std::to_string(want));
    }
    for (const auto& [file, sizes, want] : std::vector<std::tuple<std::string, std::vector<double>, double>>{{"fillet_hair_over_wall", {4.99995, 5, 5.000001, 5.00004, 5.00005, 5.00006}, 7889.9703},
             {"fillet_hair_under_wall", {9.9999, 9.99995, 9.99999, 10}, 4879.7933}}) {
        Part p;
        if (!mine() || !open(file, p)) continue;
        for (Feature& f : p.features) if (f.kind == Kind::Fillet) for (double r : sizes) {
            f.radius = r;
            solid(p, file + " at " + std::to_string(r), want, 0.03); // 0.1 um over the round
        }
    }
    if (mine()) { // A corner cut flat takes off a sixth of the box its three distances make, also when they are whole edges.
        for (const std::array<double, 3>& d : {std::array<double, 3>{0.5, 0.5, 0.5}, {2, 2, 2}, {0.5, 1, 2}}) {
            Part p;
            prim(p, "cube1", Shape::Block, Op::Base, 0, 0, 0, 2, 2, 2);
            Feature c; c.id = "chamfer1"; c.kind = Kind::Chamfer; c.op = Op::Union; c.radius = d[0]; c.radius2 = d[1]; c.radius3 = d[2]; c.blendType = d[0] == d[2] ? 0 : 1;
            PlaneRef corner; corner.type = PlaneRef::Point;
            const Build plain = rebuild(p);
            TopExp_Explorer x(plain.shape, TopAbs_VERTEX);
            const gp_Pnt at = BRep_Tool::Pnt(TopoDS::Vertex(x.Current()));
            for (int k = 0; k < 3; ++k) corner.hint[k] = at.Coord(k + 1) / p.scale;
            c.planeRefs = {corner};
            p.features.push_back(c);
            const Build b = rebuild(p);
            const double unit = std::pow(p.scale, 3), left = exactVolume(plain.shape) - exactVolume(b.shape), want = d[0] * d[1] * d[2] / 6 * unit * 1e9;
            check(b.ok && b.issues.empty() && std::abs(left - want) <= 1e-6 * want, "a corner cut " + std::to_string(d[0]) + " x " + std::to_string(d[1]) + " x " + std::to_string(d[2]) + " takes off " + std::to_string(left) + ", expected " + std::to_string(want) + " " + b.error + (b.issues.empty() ? "" : b.issues[0].msg));
        }
    }
    if (mine()) { // The top loop's rounds share a top 10 mm wide, so past 5 they meet and it goes. The cut left a 13.9 mm3 piece of it
      // standing at 5.25 and called that done. Right, or refused; never wrong.
        Part p;
        if (open("fillet_l_top_loop", p)) for (Feature& f : p.features) if (f.kind == Kind::Fillet)
            for (const auto& [r, want] : std::vector<std::pair<double, double>>{{4.9995, 7890.0676}, {5, 7889.9704}, {5.25, 7840.3663}, {6, 7681.0922}}) {
                f.radius = r;
                const std::string at = "a loop on a narrow top at " + std::to_string(r);
                if (r <= 5 || r == 6) { solid(p, at, want, 0.02); continue; }
                const Build b = rebuild(p);
                if (b.ok) check(std::abs(exactVolume(b.shape) - want) <= 0.02, at + ": volume " + std::to_string(exactVolume(b.shape)) + " mm3, expected " + std::to_string(want));
                else check(!b.error.empty(), at + ": refused, saying why");
            }
    }
    if (mine()) { // Both rims of a wall 8 high at 4.004: the second round ran onto the first and came out 3.8 mm3 off, with no warning.
        Part p;
        if (open("fillet_stadium_both_full", p)) for (Feature& f : p.features) if (f.kind == Kind::Fillet) {
            f.radius = 4.004;
            const Build b = rebuild(p);
            const double want = 8 * (800 + 100 * pi) + 2 * ridge(80 + 20 * pi, 2 * pi, 4.004);
            if (b.ok) check(std::abs(exactVolume(b.shape) - want) <= 0.02, "both rims at 4.004: volume " + std::to_string(exactVolume(b.shape)) + " mm3, expected " + std::to_string(want));
            else check(!b.error.empty(), "both rims at 4.004: refused, saying why");
        }
    }
    struct Case { const char* file; double volume, within; };
    // Corners where three or more blends meet, at the largest size that fits (walls and strips shrink to a line or a point),
    // against calculated volumes. The kernel's own fillets came out up to 255 mm3 off on these, with no warning.
    for (const Case& c : std::vector<Case>{
        {"fillet_box_all_twelve", 6659.775322, 1e-3},
        {"fillet_boss_sides_and_foot", 10744.735899, 1e-3},
        {"fillet_box_upright_and_top", 5721.828491, 1e-3},
        {"fillet_pocket_all_hollows", 16532.802449, 1e-3},
        {"fillet_box_corner_full", 4879.793266, 1e-3},
        {"fillet_l_notch_mixed", 8159.289304, 1e-3},
        // Two pipes as wide as each other: the walls run together at two points, and the blends shrink to nothing there.
        // A ball's unreachable space, counted, adds 56.72 to the sharp part's 6764.81; at 6 the kernel failed.
        {"fillet_crossing_pipes", 6821.5228, 1e-2}, {"fillet_crossing_pipes_full", 6984.8564, 1e-2},
        // The user's part: a round as high as its wall in places, along an edge the kernel left as 141 short straight lines.
        // Its own offset walls, bordered by such lines, measure 1.4 mm3 apart at two precisions, so no closer than that.
        {"fillet_held_on_bent_edge", 189203.0837, 3},
        // Taller than its wall, a rim's round ends on the face beyond: along part of the way, or all round. The first also
        // worked out point by point from what a ball can reach (33641.80); the kernel's was 108 mm3 off.
        {"fillet_slanted_hole_past_far_edge", 33641.7226, 0.1}, {"fillet_ring_rim_past_far_edge", 13876.0819, 1e-2}, {"fillet_notch_both_sides", 34100.1921, 1e-2}, {"chamfer_over_groove", 703618151, 200}, {"fillet_slanted_hole_past_both", 33026.978, 0.1},
        // Fillets on fillets, by slices: rounds first and then the edges running up into them, smaller, equal and larger; and one that ends on a chamfer just as wide.
        {"fillet_stack_box_1c5_one5", 23556.2315, 1e-3}, {"fillet_stack_box_top2_then_up5", 23472.3029, 1e-3}, {"fillet_stack_box_top2_then_up8", 22819.7611, 1e-3},
        {"fillet_stack_box_top5_then_up8", 22344.3548, 1e-3}, {"fillet_stack_box_top5_then_up2", 23234.2563, 1e-3}, {"fillet_stack_box_top3_then_up2", 23674.8425, 1e-3},
        {"fillet_stack_box_top5_then_up5", 22903.3920, 1e-3}, {"fillet_stack_pocket_floor4_then_up2", 21991.5832, 1e-3}, {"fillet_stack_pocket_floor4_then_up4", 22060.5074, 1e-3},
        // Refused once: a contact that ends right on a corner, or goes through one within the resolution; a wall's border that goes there already;
        // round a torus, a border that measures nearer than it is.
        {"fillet_contact_ends_on_wall_corner", 23837.2433, 1e-3}, {"fillet_notch_hair_under_ledge", 7617.3959, 1e-3}, {"fillet_notch_hair_over_ledge", 7617.4116, 1e-3},
        // A rim broken by a block, one contact clear of it; two contacts held on edges that meet at the box's own corner (15.1 mm calculated: 535676.6).
        {"fillet_round_a_block_on_its_rim", 1917815970.7834, 20}, {"fillet_round_a_block_past_its_corner", 1904706501.116, 20},
        // The round clears the block's side: two pieces of the face in front are one again. One side held at the box's corner, the other free or held later (calculated: 530535.7 and 539853.8).
        {"fillet_closes_groove_beside_block", 1900450770.93, 20}, {"fillet_closes_groove_beside_block_mirrored", 1900450775.2360, 20},
        {"fillet_one_edge_held_other_free", 530537.0840, 0.1}, {"fillet_held_to_far_edges", 539855.6309, 0.1},
        // It comes back onto its wall only past the edge's own end: calculated.
        {"fillet_wall_changes_past_edge_end", 8218.4999, 1e-3}, {"fillet_wall_changes_past_edge_end_mirrored", 8218.4999, 1e-3},
        {"fillet_contact_held_to_both_box_edges", 535678.2687, 0.1}, {"fillet_contact_held_to_both_box_edges_small", 531303.7423, 0.1},
        {"fillet_wall_border_goes_there_already", 8322.5614, 1e-3}, {"fillet_ring_border_nearer_than_contact", 1941246818.99, 200},
        {"fillet_stack_boss_top4_then_up2", 16408.4168, 1e-3}, {"fillet_stack_boss_top4_then_up4", 16339.4926, 1e-3},
        // A chamfer, or a fillet of two sizes or a varying one, stays as wide up there: it ends on the rounds. And walls 5 degrees from level.
        {"fillet_stack_between_rounds_chamfer", 23077.8487, 1e-3}, {"fillet_stack_between_rounds_uneven", 23275.8018, 1e-3}, {"fillet_stack_between_rounds_varying", 23106.4582, 1e-3},
        {"fillet_stack_level_walls", 2827524.2262, 1e-2},
        // Round a corner tighter than the blend: exact, by the outline's area at each height.
        {"fillet_past_corner_radius", 45387.5865, 1e-2}, {"fillet_pocket_floor_past_corner_radius", 101107.2993, 1e-2}, {"fillet_past_corner_and_height", 8143.5419, 1e-2},
        {"fillet_hair_under_corner_radius", 7907.2239, 1e-3}, {"fillet_hair_over_corner_radius", 7907.1948, 1e-3}, {"fillet_touching_corner_radius", 7907.2088, 1e-3},
        // Rounds that are exact half circles: the walls' tangents never meet, and what's left is a full cylinder.
        {"fillet_half_disc_round", 1000 * pi, 1e-2}, {"fillet_segment_acute_round", 250 * pi, 1e-2}, {"fillet_segment_obtuse_round", 2250 * pi, 1e-2},
        {"chamfer_box_corner", 5748.000000, 1e-3},
        {"chamfer_box_all_edges", 5064.000000, 1e-3},
        {"chamfer_box_all_edges_full", 3666.666667, 1e-3}}) {
        Part p;
        if (mine() && open(c.file, p)) solid(p, c.file, c.volume, c.within);
    }
    // Round a boss, a foot larger than the boss is tall has nothing to sit on: the cut method made a collar standing above it.
    if (Part p; mine() && open("fillet_boss_foot_over_height", p)) refused(p, "fillet_boss_foot_over_height", "The most that fits is 10.");
    // Two rounds on one flat wall 44 mm wide; a wall wider than its edge is long, taken whole.
    if (Part p; mine() && open("surface_guardrail_shared_wall_too_narrow", p)) refused(p, "surface_guardrail_shared_wall_too_narrow", "which two of its edges share. It has to be under 42.9056.");
    if (Part p; mine() && open("surface_wall_wide_as_high", p)) refused(p, "surface_wall_wide_as_high", "the surface would come apart");
    // A ball corner's mesh follows the ball's own grid: with its pole in the middle, its arcs took up to 228 points each.
    for (const char* file : {"fillet_box_all_twelve", "fillet_pocket_all_hollows"}) {
        Part p;
        if (!mine() || !open(file, p)) continue;
        const Out o = make(p);
        int irregular = 0;
        for (const TopoStat& q : topologyQuality(o.m)) irregular += q.irregular;
        check(irregular < 50, std::string(file) + ": its corners mesh as grids: " + std::to_string(irregular) + " irregular points");
    }
    for (const Case& c : std::vector<Case>{
        {"fillet_boss_foot_one", 10645.840734641, 1e-3}, {"fillet_flush_boss_foot", 10798.5694215705, 1e-3},
        {"fillet_boss_foot_loop", 10908.3777411795, 1e-3}, {"fillet_notch_top_two", 7617.40378300006, 1e-3}, {"fillet_l_top_loop", 7889.97039476925, 1e-3}, {"fillet_pocket_rim_loop", 14580.5890901797, 1e-3},
        {"fillet_boss_foot_asym", 10560 + 16 * corner * 4, 1e-3},
        {"fillet_cylinder_rim_full", pi * 3200 + ridge(40 * pi, 2 * pi, 8), 1e-3}, {"fillet_plate_hole_full", 36000 - pi * 640 + ridge(16 * pi, -2 * pi, 10), 1e-3},
        {"fillet_round_boss_full", 36000 + pi * 640 - ridge(16 * pi, -2 * pi, 10), 1e-3}, {"fillet_stadium_both_full", 8 * (800 + 100 * pi) + 2 * ridge(80 + 20 * pi, 2 * pi, 4), 1e-3},
        {"fillet_half_disc_full", 2000 * pi + ridge(20 * pi, pi, 10), 2e-3}, {"fillet_pocket_rim_full", 84711.6597, 1e-3}}) {
        Part p;
        if (mine() && open(c.file, p)) solid(p, c.file, c.volume, c.within);
    }
    // Blends and cuts repeated on bodies of their own, side by side: the same as one after the other. Two of those bodies touch along a circle, so its mesh isn't checked.
    if (Part p; mine() && open("pattern_cuts_and_blends_on_own_bodies", p)) {
        const Build b = rebuild(p);
        check(b.ok && BRepCheck_Analyzer(b.shape).IsValid(), "pattern_cuts_and_blends_on_own_bodies: builds and is valid: " + b.error);
        if (b.ok) check(std::abs(exactVolume(b.shape) - 425826511.7466) < 100, "pattern_cuts_and_blends_on_own_bodies: volume " + std::to_string(exactVolume(b.shape)));
    }
    // An edge that ends almost along a sphere: the blend runs on until its contacts are past the faces there. Two bodies.
    for (const auto& [file, want] : std::vector<std::pair<std::string, double>>{{"fillet_runs_far_past_torus_end", 2784484365.0291}, {"fillet_runs_far_past_torus_end_small", 2784333316.3375}}) if (Part p; mine() && open(file, p)) {
        const Out o = make(p);
        check(o.b.ok && o.m.ok && o.c.closed(), file + ": builds, closed: " + o.b.error);
        if (o.b.ok) check(std::abs(exactVolume(o.b.shape) - want) < 200, file + ": volume " + std::to_string(exactVolume(o.b.shape)));
    }
    if (Part p; mine() && open("surface_guardrail_rounds_cross", p)) { // the user's guardrail at 42.9: two rounds that cross on a wall they share
        const Build b = rebuild(p);
        GProp_GProps g;
        if (b.ok) BRepGProp::SurfaceProperties(b.shape, g, 1e-10);
        check(b.ok && std::abs(g.Mass() * 1e6 - 1285215.4989) < 0.01, "surface_guardrail_rounds_cross: area " + std::to_string(g.Mass() * 1e6) + " " + b.error);
    }
    if (Part p; mine() && open("fillet_end_curve_bends_sharply", p)) { // moving its ends a hair rebuilt an end curve from 129 places: a sharp bend between two of them came out 2 mm off
        const Out o = make(p);
        check(o.b.ok && o.m.ok && o.c.closed(), "fillet_end_curve_bends_sharply: builds, closed: " + o.b.error);
        if (o.b.ok) check(std::abs(exactVolume(o.b.shape) - 2784691580.0) < 200, "fillet_end_curve_bends_sharply: volume " + std::to_string(exactVolume(o.b.shape)));
    }
    if (mine()) { // a random part: the boolean gave the body back uncut, 195 mm3 off by rounding, and it counted as built with an open mesh
        Part p;
        if (open("fillet_cut_did_nothing", p)) if (Feature* f = feat(p, "b1")) {
            Part without = p;
            without.features.pop_back();
            const double before = exactVolume(rebuild(without).shape);
            for (const double r : {0.02, 0.05, 0.0911, 0.1}) {
                f->radius = r;
                const Out o = make(p);
                const std::string at = "a cut that did nothing, " + std::to_string(r);
                if (o.b.ok) check(o.c.closed() && exactVolume(o.b.shape) < before - 1e5, at + ": closed, and it took material");
                else check(!o.b.error.empty() && r > 0.02, at + ": refused, saying why: " + o.b.error);
            }
        }
    }
}
// The user's WLG1, its copies added one at a time against all at once, as every part with a pattern is after its group.
static void patternCountOnWlg1() {
    Part wlg1;
    if (loadProject("tests/parts/wlg1.anv", wlg1)) {
        comparePatternBatch(wlg1, rebuild(wlg1));
        // A count from an expression is whole: 5/2 copies rounds half up to 3 (the user's choice), 6/2 builds.
        Feature* pat = feat(wlg1, "circularpattern1");
        check(pat != nullptr, "patterns: WLG1 has its circular pattern");
        if (pat) {
            pat->exprs["count"] = "5/2";
            Build half = rebuild(wlg1);
            const Feature* made = half.ok ? findFeature(half.resolved, "circularpattern1") : nullptr;
            check(made && made->a == 3,"patterns: a count of 5/2 rounds up to 3: " + half.error);
            pat->exprs["count"] = "6/2";
            check(rebuild(wlg1).ok, "patterns: a count of 6/2 builds");
        }
    }
    check(g_patternParts > 0, "patterns: parts to compare");
}

int main(int argc, char** argv) {
    std::setvbuf(stdout, nullptr, _IONBF, 0); // a run killed for hanging still shows how far it got
    { std::error_code ec; std::filesystem::create_directories(g_outDir, ec); } // a fresh checkout has no samples folder, and single groups write there
    if (argc >= 3 && std::string(argv[1]) == "--exact") { // --exact <file.anv>...: one line a part that changes if any digit of its shape, a face's name or a warning does
        for (int i = 2; i < argc; ++i) {
            Part p; std::string err;
            if (!loadProject(argv[i], p, &err)) { std::printf("%s can't be loaded: %s\n", argv[i], err.c_str()); continue; }
            const Build b = rebuild(p);
            const std::string all = everyDigit(b);
            uint64_t h = 1469598103934665603ull;
            for (const char c : all) h = (h ^ (unsigned char)c) * 1099511628211ull;
            GProp_GProps v, a;
            if (b.ok) { BRepGProp::VolumeProperties(b.shape, v); BRepGProp::SurfaceProperties(b.shape, a); }
            std::printf("%s ok=%d %016llx volume %.17g area %.17g faces %zu warnings %zu %s\n", std::filesystem::path(argv[i]).stem().string().c_str(), b.ok ? 1 : 0, (unsigned long long)h, v.Mass() * 1e9, a.Mass() * 1e6, b.faces.size(), b.issues.size(), b.error.c_str());
        }
        return 0;
    }
    if (argc == 2 && std::string(argv[1]) == "--refs") { referenceTests(); upToTests(); std::printf("RESULT: %d passed, %d failed\n", g_pass, g_fail); return g_fail ? 1 : 0; } // only planes, axes and up-to ends
    if (argc == 4 && std::string(argv[1]) == "--fuse") { // --fuse <body.brep> <tool.brep>: the kernel's fuse alone, and where it grew a tolerance
        BRep_Builder rb;
        TopoDS_Shape a, t;
        if (!BRepTools::Read(a, argv[2], rb) || !BRepTools::Read(t, argv[3], rb)) { std::printf("can't read\n"); return 2; }
        BRepAlgoAPI_Fuse fu;
        TopTools_ListOfShape args, tools;
        args.Append(a);
        tools.Append(t);
        fu.SetArguments(args);
        fu.SetTools(tools);
        fu.SetNonDestructive(true);
        if (const char* g = std::getenv("FUSE_GLUE")) fu.SetGlue(std::atoi(g) == 2 ? BOPAlgo_GlueFull : BOPAlgo_GlueShift);
        fu.Build();
        if (!fu.IsDone() || fu.HasErrors()) { std::printf("fuse failed\n"); return 1; }
        {
            auto vol = [](const TopoDS_Shape& s) { GProp_GProps g; BRepGProp::VolumeProperties(s, g); return g.Mass() * 1e9; };
            BRepCheck_Analyzer chk(fu.Shape());
            std::printf("body %.4f + tool %.4f -> fused volume %.4f mm3 valid=%d\n", vol(a), vol(t), vol(fu.Shape()), (int)chk.IsValid());
        }
        for (TopExp_Explorer x(t, TopAbs_EDGE); x.More(); x.Next()) { // the tool's own edges that came in loose
            const TopoDS_Edge e = TopoDS::Edge(x.Current());
            if (BRep_Tool::Tolerance(e) < 1e-4) continue;
            TopoDS_Vertex e0, e1;
            TopExp::Vertices(e, e0, e1);
            const gp_Pnt q0 = BRep_Tool::Pnt(e0), q1 = BRep_Tool::Pnt(e1);
            std::printf("tool edge tol %.4f mm (%.4f %.4f %.4f)->(%.4f %.4f %.4f)\n", BRep_Tool::Tolerance(e) * 1e3, q0.X() * 1e3, q0.Y() * 1e3, q0.Z() * 1e3, q1.X() * 1e3, q1.Y() * 1e3, q1.Z() * 1e3);
        }
        TopTools_IndexedMapOfShape aEdges, tEdges;
        TopExp::MapShapes(a, TopAbs_EDGE, aEdges);
        TopExp::MapShapes(t, TopAbs_EDGE, tEdges);
        auto origin = [&](const TopoDS_Shape& e) -> std::string {
            if (aEdges.Contains(e)) return "body";
            if (tEdges.Contains(e)) return "tool";
            for (int i = 1; i <= aEdges.Extent(); ++i) for (TopTools_ListOfShape::Iterator it(fu.Modified(aEdges(i))); it.More(); it.Next()) if (it.Value().IsSame(e)) return "body piece";
            for (int i = 1; i <= tEdges.Extent(); ++i) for (TopTools_ListOfShape::Iterator it(fu.Modified(tEdges(i))); it.More(); it.Next()) if (it.Value().IsSame(e)) return "tool piece";
            return "new (intersection)";
        };
        TopTools_IndexedDataMapOfShapeListOfShape v2e;
        TopExp::MapShapesAndAncestors(fu.Shape(), TopAbs_VERTEX, TopAbs_EDGE, v2e);
        double maxTol = 0;
        for (int i = 1; i <= v2e.Extent(); ++i) {
            const TopoDS_Vertex v = TopoDS::Vertex(v2e.FindKey(i));
            const double tol = BRep_Tool::Tolerance(v);
            maxTol = std::max(maxTol, tol);
            if (tol < 1e-4) continue;
            const gp_Pnt p = BRep_Tool::Pnt(v);
            std::printf("vertex (%.4f %.4f %.4f) mm tol %.4f mm\n", p.X() * 1e3, p.Y() * 1e3, p.Z() * 1e3, tol * 1e3);
            TopTools_IndexedMapOfShape seen;
            for (TopTools_ListOfShape::Iterator it(v2e.FindFromIndex(i)); it.More(); it.Next()) {
                if (seen.Contains(it.Value())) continue;
                seen.Add(it.Value());
                const TopoDS_Edge e = TopoDS::Edge(it.Value());
                TopoDS_Vertex e0, e1;
                TopExp::Vertices(e, e0, e1);
                const gp_Pnt q0 = BRep_Tool::Pnt(e0), q1 = BRep_Tool::Pnt(e1);
                BRepAdaptor_Curve c(e);
                std::printf("  edge %s, %s, length %.4f mm, tol %.4f mm, (%.4f %.4f %.4f)->(%.4f %.4f %.4f)\n", origin(e).c_str(),
                            GeomAbs_CurveType(c.GetType()) == GeomAbs_Line ? "line" : "curve", GCPnts_AbscissaPoint::Length(c) * 1e3, BRep_Tool::Tolerance(e) * 1e3,
                            q0.X() * 1e3, q0.Y() * 1e3, q0.Z() * 1e3, q1.X() * 1e3, q1.Y() * 1e3, q1.Z() * 1e3);
            }
        }
        std::printf("max vertex tol %.4f mm\n", maxTol * 1e3);
        return 0;
    }
    if (argc == 4 && std::string(argv[1]) == "--meshvolume") { // --meshvolume <part.anv> <mm>: the volume of a fine triangulation, at two finenesses, and the limit
        Part p; std::string err;
        if (!loadProject(argv[2], p, &err)) return 2;
        const Build b = rebuild(p);
        if (!b.ok) { std::printf("not built: %s\n", b.error.c_str()); return 1; }
        double was = 0;
        for (double d : {std::atof(argv[3]) * 4, std::atof(argv[3])}) {
            BRepTools::Clean(b.shape);
            BRepMesh_IncrementalMesh(b.shape, d * 1e-3, false, 0.5, true);
            double v = 0;
            for (TopExp_Explorer x(b.shape, TopAbs_FACE); x.More(); x.Next()) {
                TopLoc_Location at; const TopoDS_Face F = TopoDS::Face(x.Current());
                const Handle(Poly_Triangulation) m = BRep_Tool::Triangulation(F, at);
                if (m.IsNull()) { std::printf("a face has no mesh\n"); continue; }
                double one = 0;
                for (int i = 1; i <= m->NbTriangles(); ++i) { int q, r, s2; m->Triangle(i).Get(q, r, s2); const gp_XYZ A = m->Node(q).Transformed(at).XYZ(), B = m->Node(r).Transformed(at).XYZ(), C = m->Node(s2).Transformed(at).XYZ(); one += A.Dot(B.Crossed(C)) / 6; }
                v += F.Orientation() == TopAbs_REVERSED ? -one : one;
            }
            std::printf("mesh %.4g mm: %.4f mm3\n", d, v * 1e9);
            if (was) std::printf("limit: %.4f mm3\n", (v + (v - was) / 3) * 1e9);
            was = v;
        }
        return 0;
    }
    if ((argc == 3 || argc == 6) && std::string(argv[1]) == "--volume") { // --volume <part.anv> [x y z]: rebuild only, then the exact solid volume, summed from that point in mm (a closed skin gives the same from any)
        std::setvbuf(stdout, nullptr, _IOFBF, 1 << 16); // a long trace took 40 s to write, 1 s to compute
        Part p; std::string err;
        if (!loadProject(argv[2], p, &err)) { std::printf("%s\n", err.c_str()); return 2; }
        const Build b = rebuild(p);
        GProp_GProps g;
        if (b.ok && argc == 3) BRepGProp::VolumeProperties(b.shape, g, 1e-10);
        if (b.ok && argc == 6) for (TopExp_Explorer x(b.shape, TopAbs_FACE); x.More(); x.Next()) { // face by face: the kernel's own sum starts from the shape's middle, wherever that is
            BRepGProp_Face face(TopoDS::Face(x.Current()));
            BRepGProp_Domain border(TopoDS::Face(x.Current()));
            g.Add(BRepGProp_Vinert(face, border, gp_Pnt(std::atof(argv[3]) * 1e-3, std::atof(argv[4]) * 1e-3, std::atof(argv[5]) * 1e-3), 1e-10));
        } // refined until it settles: the plain measure is up to 1% off on rational faces
        int n = 0;
        for (TopExp_Explorer x(b.shape, TopAbs_SOLID); b.ok && x.More(); x.Next()) ++n;
        std::printf("build ok=%d volume %.4f mm3 in %d solid(s) %s\n", b.ok, b.ok ? g.Mass() * 1e9 : 0.0, n, b.error.c_str());
        if (b.ok && !n) { GProp_GProps a; BRepGProp::SurfaceProperties(b.shape, a, 1e-10); std::printf("open surface, area %.4f mm2\n", a.Mass() * 1e6); }
        for (const Issue& i : b.issues) std::printf("issue: %s\n", i.msg.c_str());
        return b.ok ? 0 : 1;
    }
    // --cache <k> <n>: every nth part from k, so n of them can run at once.
    if ((argc == 2 || argc == 4) && std::string(argv[1]) == "--cache") { rebuildCacheTests(argc == 4 ? std::max(0, std::atoi(argv[2])) : 0, argc == 4 ? std::max(1, std::atoi(argv[3])) : 1); std::printf("RESULT: %d passed, %d failed\n", g_pass, g_fail); return g_fail ? 1 : 0; }
    if (argc == 2 && std::string(argv[1]) == "--bothsides") { padBothSides(0, 1); std::printf("%d passed, %d failed\n", g_pass, g_fail); return g_fail ? 1 : 0; }
    if (argc == 2 && std::string(argv[1]) == "--blends") { blendTypes(); std::printf("RESULT: %d passed, %d failed\n", g_pass, g_fail); return g_fail ? 1 : 0; }
    if (argc > 1 && std::string(argv[1]) == "--corners") { cornerTests(); std::printf("RESULT: %d passed, %d failed\n", g_pass, g_fail); return g_fail ? 1 : 0; }
    if (argc > 1 && std::string(argv[1]) == "--thickness") { thicknessTests(); std::printf("RESULT: %d passed, %d failed\n", g_pass, g_fail); return g_fail ? 1 : 0; }
    if (argc > 1 && std::string(argv[1]) == "--points") { pointTests(); namedPointTests(); axisTests(); std::printf("RESULT: %d passed, %d failed\n", g_pass, g_fail); return g_fail ? 1 : 0; } // only these, in seconds
    if (argc > 1 && std::string(argv[1]) == "--space") { spaceTests(); std::printf("RESULT: %d passed, %d failed\n", g_pass, g_fail); return g_fail ? 1 : 0; } // only these, in seconds
    std::setvbuf(stdout, nullptr, _IONBF, 0); // a crash must not swallow the results printed before it
    // --layout <part.anv|dir> [out dir]: the experimental layout mesher (src/layout.cpp) on one part or every part in a
    // folder: patches, chords, quads, poles beyond what the shape needs, and the current mesher's score beside it. With
    // an out dir, each result is written there as <name>_layout.fbx.
    if ((argc == 3 || argc == 4) && (std::string(argv[1]) == "--layout" || std::string(argv[1]) == "--flayout" || std::string(argv[1]) == "--qfield")) {
        const bool v4 = std::string(argv[1]) == "--flayout"; // the feature-built layout
        const bool qf = std::string(argv[1]) == "--qfield";  // the field-guided layout (qfield.cpp)
        std::vector<std::string> files;
        if (std::filesystem::is_directory(argv[2])) { for (const auto& e : std::filesystem::directory_iterator(argv[2])) if (e.path().extension() == ".anv") files.push_back(e.path().string()); }
        else files.push_back(argv[2]);
        std::sort(files.begin(), files.end());
        int ok = 0;
        for (const std::string& file : files) {
            Part p;
            std::string err;
            const std::string name = std::filesystem::path(file).stem().string();
            if (!loadProject(file, p, &err)) { std::printf("  %-26s can't load: %s\n", name.c_str(), err.c_str()); continue; }
            const Build b = rebuild(p);
            LayoutReport r;
            const GameMesh m = qf ? fieldLayoutMesh(p, b, r) : v4 ? featureLayoutMesh(p, b, r) : layoutMesh(p, b, r);
            const GameMesh old = b.ok ? buildMesh(p, b) : GameMesh{};
            if (qf) { // results even when not every patch worked, to look at
                std::string vals; for (auto& [v, n] : r.valence) vals += " " + std::to_string(n) + "x" + std::to_string(v);
                std::printf("  %-26s %s  %3d patches %3d lines %5d quads (now %4zu polys)  bad patches %d  folded %d  open %d  valence%s\n", name.c_str(), r.ok ? "ok  " : "FAIL", r.patches, r.chords, r.quads, old.polys.size(), r.irregular, r.coarse, r.openEdges, vals.c_str());
                if (!r.ok) std::printf("      %s\n", r.why.c_str());
                if (r.ok) ++ok;
                if (argc == 4 && m.ok) { std::filesystem::create_directories(argv[3]); writeFbx(m, std::string(argv[3]) + "/" + name + "_field.fbx", &err); }
                continue;
            }
            int oldScore = 0; for (const TopoStat& t : topologyQuality(old)) oldScore += t.score();
            if (!r.ok) {
                std::printf("  %-26s unsupported: %s\n", name.c_str(), r.why.c_str());
                if (argc == 4 && m.ok && std::getenv("ANVIL_LAYOUTDEBUG")) { std::filesystem::create_directories(argv[3]); writeFbx(m, std::string(argv[3]) + "/" + name + "_failed.fbx", &err); } // to look at what went wrong
                continue;
            }
            ++ok;
            std::string vals;
            for (auto& [v, n] : r.valence) vals += " " + std::to_string(n) + "x" + std::to_string(v);
            if (v4) layoutUvs(p, m, name, false);
            std::printf("  %-26s %3d patches %4d quads (now %4zu polys)  irregular %d (off by %d, worst %d)  coarse %d  valence%s\n", name.c_str(), r.patches, r.quads, old.polys.size(), r.irregular, r.irregularSum, r.worst, r.coarse, vals.c_str());
            if (argc == 4) { std::filesystem::create_directories(argv[3]); writeFbx(m, std::string(argv[3]) + "/" + name + "_layout.fbx", &err); }
        }
        std::printf("%d of %zu laid out\n", ok, files.size());
        return 0;
    }
    if (argc == 3 && std::string(argv[1]) == "--refparts") { refParts(argv[2]); std::printf("%d passed, %d failed\n", g_pass, g_fail); return g_fail ? 1 : 0; }
    if (argc == 3 && std::string(argv[1]) == "--diag") return diag(argv[2]);
    // --faces <file.anv> <root prefix>: each matching face's edges, their length, ends (mm) and the face across them.
    if (argc == 4 && std::string(argv[1]) == "--faces") {
        Part p;
        std::string err;
        if (!loadProject(argv[2], p, &err)) { std::printf("%s\n", err.c_str()); return 1; }
        Build b = rebuild(p);
        if (!b.ok) { std::printf("build failed: %s\n", b.error.c_str()); return 1; }
        TopTools_IndexedDataMapOfShapeListOfShape e2f;
        TopExp::MapShapesAndAncestors(b.shape, TopAbs_EDGE, TopAbs_FACE, e2f);
        auto rootOf = [&](const TopoDS_Shape& s) { for (const FaceRec& r : b.faces) if (r.face.IsSame(s)) return r.root; return std::string("?"); };
        const double mm = 1000 * b.resolved.scale > 0 ? 1 / b.resolved.scale : 1;
        int n = 0;
        for (const FaceRec& r : b.faces) {
            if (r.root.rfind(argv[3], 0) != 0) continue;
            GProp_GProps whole; BRepGProp::SurfaceProperties(r.face, whole); std::printf("face %d %s area %.4f\n", ++n, r.root.c_str(), whole.Mass() * mm * mm);
            for (TopExp_Explorer ex(r.face, TopAbs_EDGE); ex.More(); ex.Next()) {
                const TopoDS_Shape& e = ex.Current();
                GProp_GProps g;
                BRepGProp::LinearProperties(e, g);
                TopoDS_Vertex v0, v1;
                TopExp::Vertices(TopoDS::Edge(e), v0, v1);
                const gp_Pnt a = v0.IsNull() ? gp_Pnt() : BRep_Tool::Pnt(v0), c = v1.IsNull() ? gp_Pnt() : BRep_Tool::Pnt(v1);
                std::string across = "-";
                if (e2f.Contains(e)) for (TopTools_ListOfShape::Iterator it(e2f.FindFromKey(e)); it.More(); it.Next()) if (!it.Value().IsSame(r.face)) across = rootOf(it.Value());
                std::printf("  len %.3f  (%.2f %.2f %.2f) -> (%.2f %.2f %.2f) tol %.3f %.3f %.3f  %s\n", g.Mass() * mm, a.X() * mm, a.Y() * mm, a.Z() * mm, c.X() * mm, c.Y() * mm, c.Z() * mm, v0.IsNull() ? 0 : BRep_Tool::Tolerance(v0) * mm, BRep_Tool::Tolerance(TopoDS::Edge(e)) * mm, v1.IsNull() ? 0 : BRep_Tool::Tolerance(v1) * mm, across.c_str());
            }
        }
        return 0;
    }
    // --topo <file.anv> <out.bmp> <face id part>: the polygons of every face whose id contains that text, drawn in UV space,
    // quads outlined, triangles filled red, n-gons none (the mesh has none). "*" draws them all. For checking topology.
    if (argc == 5 && std::string(argv[1]) == "--topo") {
        Part p;
        std::string err;
        if (!loadProject(argv[2], p, &err)) { std::printf("%s\n", err.c_str()); return 1; }
        Build b = rebuild(p);
        if (!b.ok) { std::printf("build failed: %s\n", b.error.c_str()); return 1; }
        GameMesh m = buildMesh(p, b);
        if (!m.ok) { std::printf("mesh failed\n"); return 1; }
        const std::string want = argv[4];
        int only = -1; // "=id": that one face (the first with the id), not every face whose id contains the text
        if (!want.empty() && want[0] == '=') for (size_t f = 0; f < m.faces.size() && only < 0; ++f) if (m.faces[f].id == want.substr(1)) only = (int)f;
        auto picked = [&](const Poly& q) { return want == "*" || (only >= 0 ? q.face == only : m.faces[q.face].id.find(want) != std::string::npos); };
        double x0 = 1e300, y0 = 1e300, x1 = -1e300, y1 = -1e300;
        int quads = 0, tris = 0;
        for (const Poly& q : m.polys) {
            if (!picked(q)) continue;
            (q.n == 4 ? quads : tris)++;
            for (int k = 0; k < q.n; ++k) { const Vert& v = m.verts[q.v[k]]; x0 = std::min(x0, v.uv[0]); x1 = std::max(x1, v.uv[0]); y0 = std::min(y0, v.uv[1]); y1 = std::max(y1, v.uv[1]); }
        }
        std::printf("%d quads, %d triangles, mesh hash %016llx\n", quads, tris, (unsigned long long)meshHash(m));
        if (std::getenv("ANVIL_FACEHASH"))
            for (size_t f = 0; f < m.faces.size(); ++f) {
                uint64_t h = 1469598103934665603ULL;
                for (size_t t = 0; t < m.triFace.size(); ++t) {
                    if (m.triFace[t] != (int)f) continue;
                    for (int k = 0; k < 3; ++k) { const Vert& v = m.verts[m.idx[t * 3 + k]]; const unsigned char* c = (const unsigned char*)&v; for (size_t b = 0; b < sizeof(Vert); ++b) { h ^= c[b]; h *= 1099511628211ULL; } }
                }
                std::printf("  %-40s %016llx\n", m.faces[f].id.c_str(), (unsigned long long)h);
            }
        if (quads + tris == 0) return 1;
        const int W = 1400, H = 1400, pad = 20;
        const double s = std::min((W - 2 * pad) / std::max(x1 - x0, 1e-12), (H - 2 * pad) / std::max(y1 - y0, 1e-12));
        std::vector<unsigned char> img(W * H * 3, 255);
        auto px = [&](const Vert& v) { return std::make_pair(pad + (v.uv[0] - x0) * s, pad + (v.uv[1] - y0) * s); };
        auto put = [&](int x, int y, int r, int g, int bl) { if (x < 0 || y < 0 || x >= W || y >= H) return; unsigned char* c = &img[(y * W + x) * 3]; c[0] = (unsigned char)bl; c[1] = (unsigned char)g; c[2] = (unsigned char)r; };
        for (const Poly& q : m.polys) { // fill triangles
            if (!picked(q) || q.n != 3) continue;
            auto [ax, ay] = px(m.verts[q.v[0]]); auto [bx, by] = px(m.verts[q.v[1]]); auto [cx, cy] = px(m.verts[q.v[2]]);
            const int lx = (int)std::floor(std::min({ax, bx, cx})), hx = (int)std::ceil(std::max({ax, bx, cx})), ly = (int)std::floor(std::min({ay, by, cy})), hy = (int)std::ceil(std::max({ay, by, cy}));
            const double area = (bx - ax) * (cy - ay) - (by - ay) * (cx - ax);
            if (std::abs(area) < 1e-12) continue;
            for (int y = std::max(ly, 0); y <= std::min(hy, H - 1); ++y)
                for (int x = std::max(lx, 0); x <= std::min(hx, W - 1); ++x) {
                    const double w0 = ((bx - x) * (cy - y) - (by - y) * (cx - x)) / area, w1 = ((cx - x) * (ay - y) - (cy - y) * (ax - x)) / area;
                    if (w0 >= 0 && w1 >= 0 && w0 + w1 <= 1) put(x, y, 255, 170, 170);
                }
        }
        for (const Poly& q : m.polys) { // outlines
            if (!picked(q)) continue;
            for (int k = 0; k < q.n; ++k) {
                auto [ax, ay] = px(m.verts[q.v[k]]); auto [bx, by] = px(m.verts[q.v[(k + 1) % q.n]]);
                const int steps = (int)std::ceil(std::max(std::abs(bx - ax), std::abs(by - ay))) + 1;
                for (int i = 0; i <= steps; ++i) put((int)std::lround(ax + (bx - ax) * i / steps), (int)std::lround(ay + (by - ay) * i / steps), 0, 0, q.n == 4 ? 0 : 200);
            }
        }
        FILE* f = std::fopen(argv[3], "wb");
        if (!f) return 1;
        const int row = W * 3, size = 54 + row * H;
        unsigned char hdr[54] = {'B', 'M'};
        auto le = [&](int at, int v) { for (int k = 0; k < 4; ++k) hdr[at + k] = (unsigned char)(v >> (8 * k)); };
        le(2, size); le(10, 54); le(14, 40); le(18, W); le(22, H); hdr[26] = 1; hdr[28] = 24; le(34, row * H);
        std::fwrite(hdr, 1, 54, f);
        std::fwrite(img.data(), 1, img.size(), f);
        std::fclose(f);
        return 0;
    }
    if (argc == 4 && std::string(argv[1]) == "--fbx") { // --fbx <part.anv> <out.fbx>: that part's game mesh, as the app exports it
        Part p;
        std::string err;
        if (!loadProject(argv[2], p, &err)) { std::printf("%s\n", err.c_str()); return 1; }
        Out o = make(p);
        if (!o.b.ok || !o.m.ok) { std::printf("build or mesh failed\n"); return 1; }
        if (!writeFbx(o.m, argv[3], &err)) { std::printf("%s\n", err.c_str()); return 1; }
        return 0;
    }
    if (argc == 4 && std::string(argv[1]) == "--polys") { // --polys <part.anv> <out.txt>: each game-mesh polygon, one a line: face id, corner count, corners in meters
        Part p;
        std::string err;
        if (!loadProject(argv[2], p, &err)) { std::printf("%s\n", err.c_str()); return 1; }
        const Build b = rebuild(p);
        const GameMesh m = b.ok ? buildMesh(p, b) : GameMesh{};
        if (!m.ok) { std::printf("build or mesh failed\n"); return 1; }
        FILE* f = std::fopen(argv[3], "w");
        if (!f) { std::printf("can't write %s\n", argv[3]); return 1; }
        for (const Poly& poly : m.polys) {
            std::fprintf(f, "%s\t%d", m.faces[poly.face].id.c_str(), poly.n);
            for (uint32_t v : poly.v) std::fprintf(f, "\t%.9g %.9g %.9g", m.verts[v].p[0], m.verts[v].p[1], m.verts[v].p[2]);
            std::fputc('\n', f);
        }
        std::fclose(f);
        return 0;
    }
    if (argc == 3 && std::string(argv[1]) == "--samples") { samples(argv[2]); std::printf("%d passed, %d failed\n", g_pass, g_fail); return g_fail ? 1 : 0; }
    if (argc == 2 && std::string(argv[1]) == "--text") { textTests(); std::printf("%d passed, %d failed\n", g_pass, g_fail); return g_fail ? 1 : 0; }
    if (argc == 2 && std::string(argv[1]) == "--sketchspeed") { sketchSpeedTests(); std::printf("%d passed, %d failed\n", g_pass, g_fail); return g_fail ? 1 : 0; }
    if (argc == 2 && std::string(argv[1]) == "--sketch") { sketchTests(); faceAndTrimTests(); std::printf("%d passed, %d failed\n", g_pass, g_fail); return g_fail ? 1 : 0; }
    if (argc == 2 && std::string(argv[1]) == "--shading") { viewCameraTests(); shadingTests(); std::printf("%d passed, %d failed\n", g_pass, g_fail); return g_fail ? 1 : 0; }
    if (argc == 2 && std::string(argv[1]) == "--materials") { materialsExport(); std::printf("%d passed, %d failed\n", g_pass, g_fail); return g_fail ? 1 : 0; }
    if (argc == 2 && std::string(argv[1]) == "--leftout") { leftOutTests(); std::printf("%d passed, %d failed\n", g_pass, g_fail); return g_fail ? 1 : 0; }
    if (argc == 2 && std::string(argv[1]) == "--pointrepeat") { pointRepeatTests(); std::printf("RESULT: %d passed, %d failed\n", g_pass, g_fail); return g_fail ? 1 : 0; } // only these, in seconds
    if (argc == 2 && std::string(argv[1]) == "--measure") { measureTests(); std::printf("%d passed, %d failed\n", g_pass, g_fail); return g_fail ? 1 : 0; }
    if (argc == 2 && std::string(argv[1]) == "--tables") { tableTests(); std::printf("%d passed, %d failed\n", g_pass, g_fail); return g_fail ? 1 : 0; }
    if (argc == 2 && std::string(argv[1]) == "--pattern") { patternTests(); morePatternTests(); std::printf("%d passed, %d failed\n", g_pass, g_fail); return g_fail ? 1 : 0; }
    if (argc == 2 && std::string(argv[1]) == "--follow") { leaningPathTests(); std::printf("%d passed, %d failed\n", g_pass, g_fail); return g_fail ? 1 : 0; }
    if (argc == 2 && std::string(argv[1]) == "--patches") { patchTests(); std::printf("%d passed, %d failed\n", g_pass, g_fail); return g_fail ? 1 : 0; }
    if (argc == 2 && std::string(argv[1]) == "--varying") { varyingAndPartialBlends(); std::printf("%d passed, %d failed\n", g_pass, g_fail); return g_fail ? 1 : 0; }
    if (argc == 2 && std::string(argv[1]) == "--surface") { surfaceTests(); surfaceFilletTests(); std::printf("%d passed, %d failed\n", g_pass, g_fail); return g_fail ? 1 : 0; }
    // --fieldtime <file.anv> <feature id> <field>: changes that value 10 times, a few percent up and down, rebuilding with
    // the cache as an edit in the app does, and prints what each build cost, per feature and per meshing step.
    if (argc == 5 && std::string(argv[1]) == "--fieldtime") {
        Part p;
        std::string err;
        if (!loadProject(argv[2], p, &err)) { std::printf("%s\n", err.c_str()); return 1; }
        Feature* f = feat(p, argv[3]);
        double* v = f ? featureField(*f, argv[4]) : nullptr;
        if (!v) { std::printf("no field %s on %s\n", argv[4], argv[3]); return 1; }
        f->exprs.erase(argv[4]);
        const double base = *v;
        RebuildCache cache;
        for (int i = 0; i < 11; ++i) {
            *v = base * (1 + 0.03 * (i % 2 ? 1 : -1) * ((i + 1) / 2));
            auto t0 = std::chrono::steady_clock::now();
            Build b = rebuild(p, &cache);
            auto t1 = std::chrono::steady_clock::now();
            GameMesh m = b.ok ? buildMesh(p, b) : GameMesh{};
            auto t2 = std::chrono::steady_clock::now();
            MeshCheck c = m.ok ? checkMesh(p, m) : MeshCheck{};
            auto t3 = std::chrono::steady_clock::now();
            auto ms = [](auto a, auto b) { return std::chrono::duration<double, std::milli>(b - a).count(); };
            std::printf("%s = %.4g: kernel %4.0f ms, mesh %4.0f ms, check %3.0f ms, %d reused, %zu verts, %s, mesh %s, %d open edges, %d UV overlaps\n", argv[4], *v, ms(t0, t1), ms(t1, t2), ms(t2, t3), cache.reused, m.verts.size(),
                        b.ok ? "ok" : b.error.c_str(), m.ok ? "ok" : "failed", c.openEdges, c.uvOverlaps);
            if (i == 0 && !m.ok) for (const Issue& is : m.issues) if (is.sev == Issue::Error) { std::printf("   mesh error: %s\n", is.msg.c_str()); break; }
            if (i == 10) {
                std::printf("   kernel:");
                for (const auto& [id, t] : b.featureMs) std::printf(" %s %.0f", id.c_str(), t);
                std::printf("\n   mesh:");
                for (const auto& [id, t] : m.phaseMs) std::printf(" %s %.0f", id.c_str(), t);
                std::printf("\n   mesh hash %016llx\n", (unsigned long long)meshHash(m));
            }
        }
        return 0;
    }
    // --dragtime <file.anv> <sketch id>: moves that sketch's last point 10 times, rebuilding with the cache, as a drag
    // does with later features following, and prints what each build cost.
    if (argc == 4 && std::string(argv[1]) == "--dragtime") {
        Part p;
        std::string err;
        if (!loadProject(argv[2], p, &err)) { std::printf("%s\n", err.c_str()); return 1; }
        Sketch* sk = nullptr;
        for (Sketch& s : p.sketches) if (s.id == argv[3]) sk = &s;
        if (!sk || sk->points.empty()) { std::printf("no sketch %s with points\n", argv[3]); return 1; }
        RebuildCache cache;
        SkPoint* moving = &sk->points.back(); // the first spline control point if there is one, as --perftest drag does
        for (const SkEntity& e : sk->entities)
            if ((e.type == SkType::Bezier || e.type == SkType::Nurbs) && !e.ctrl.empty()) {
                for (SkPoint& q : sk->points) if (q.id == e.ctrl[0]) moving = &q;
                break;
            }
        for (int i = 0; i < 11; ++i) {
            if (i > 0) moving->y += (i % 2 ? 0.5 : -0.5);
            auto t0 = std::chrono::steady_clock::now();
            Build b = rebuild(p, &cache);
            auto t1 = std::chrono::steady_clock::now();
            GameMesh m = b.ok ? buildMesh(p, b) : GameMesh{};
            auto t2 = std::chrono::steady_clock::now();
            std::printf("build %2d: kernel %4.0f ms, mesh %4.0f ms, %d features reused, %s\n", i, std::chrono::duration<double, std::milli>(t1 - t0).count(),
                        std::chrono::duration<double, std::milli>(t2 - t1).count(), cache.reused, b.ok ? "ok" : b.error.c_str());
            if (i == 10) {
                double sum = 0;
                for (const auto& [id, ms] : b.featureMs) { std::printf("   %s %.1f\n", id.c_str(), ms); sum += ms; }
                std::printf("   (sum %.0f)\n   mesh:", sum);
                for (const auto& [id, ms] : m.phaseMs) std::printf(" %s %.0f", id.c_str(), ms);
                std::printf("\n   mesh hash %016llx\n", (unsigned long long)meshHash(m));
            }
        }
        return 0;
    }
    int iterations = argc > 1 ? std::atoi(argv[1]) : 1000;
    unsigned seed = argc > 2 ? (unsigned)std::atoi(argv[2]) : 12345u;
    if (argc > 3) g_outDir = argv[3];
    std::error_code ec;
    if (const char* split = std::getenv("ANVIL_TESTPART"); !split || split[0] == '0') std::filesystem::remove_all(g_failDir, ec); // the parts run together share it
    // ANVIL_TESTPART=k/n runs every n-th group from the k-th (0 first), so the parts can run side by side; all of them
    // together are the whole suite. Unset: everything, in this order.
    std::vector<std::pair<std::string, std::function<void()>>> groups{
        {"cameraTests", [&] { cameraTests(); }},
        {"scenarios", [&] { scenarios(); }},
        {"quadTests", [&] { quadTests(); }},
        {"variableTests", [&] { variableTests(); }},
        {"sketchTests", [&] { sketchTests(); }},
        {"sketchSpeedTests", [&] { sketchSpeedTests(); }},
        {"sketchEditTests", [&] { sketchEditTests(); }},
        {"faceAndTrimTests", [&] { faceAndTrimTests(); }},
        {"samples and projects", [&] { samples(g_outDir); projects(); }}, // projects reads what samples writes
        {"regressions", [&] { regressions(); meshFaultParts(); }},
        {"splitWallLimits", [&] { splitWallLimits(); }},
        {"barrelRingsJoined", [&] { barrelRingsJoined(); }},
        {"chamferMitredSweep", [&] { chamferMitredSweep(); }},
        {"curveOnOriginRef", [&] { curveOnOriginRef(); }},
        {"mirrorFillsCut", [&] { mirrorFillsCut(); }},
        {"thinFoldedArc", [&] { thinFoldedArc(); }},
        {"filletCircleInMeters", [&] { filletCircleInMeters(); }},
        {"blendTypes", [&] { blendTypes(); }},
        {"varyingAndPartialBlends", [&] { varyingAndPartialBlends(); }},
        {"filletSetSidesRoundHole", [&] { filletSetSidesRoundHole(); }},
        {"quadReferenceTripod", [&] { quadReferenceTripod(); }},
        {"materialsExport", [&] { materialsExport(); }},
        {"extrudeOptions", [&] { extrudeOptions(); }},
        {"extrudeFromTests", [&] { extrudeFromTests(); }},
        {"flawedCutKept", [&] { flawedCutKept(); }},
        {"surfaceSplitAndBorderRefs", [&] { surfaceSplitAndBorderRefs(); }},
        {"leaningPathTests", [&] { leaningPathTests(); }},
        {"surfaceExtrudeSplitBySweep", [&] { surfaceExtrudeSplitBySweep(); }},
        {"treeOrderAndPartDefaults", [&] { treeOrderAndPartDefaults(); }},
        {"upToNext", [&] { upToNext(); }},
        {"selectedRegions", [&] { selectedRegions(); }},
        {"symmetricTests", [&] { symmetricTests(); }},
        {"thinSplineCorners", [&] { thinSplineCorners(); }},
        {"axisTests", [&] { axisTests(); }},
        {"thicknessTests", [&] { thicknessTests(); }},
        {"pointTests", [&] { pointTests(); }},
        {"namedPointTests", [&] { namedPointTests(); }},
        {"cornerTests", [&] { cornerTests(); }},
        {"draftTests", [&] { draftTests(); }},
        {"extrudeDraftTests", [&] { extrudeDraftTests(); }},
        {"surfaceTests", [&] { surfaceTests(); }},
        {"surfaceFilletTests", [&] { surfaceFilletTests(); }},
        {"patchTests", [&] { patchTests(); }},
        {"upToTests", [&] { upToTests(); }},
        {"referenceTests", [&] { referenceTests(); }},
        {"textTests", [&] { textTests(); }},
        {"patternTests", [&] { patternTests(); }},
        {"tableTests", [&] { tableTests(); }},
        {"measureTests", [&] { measureTests(); }},
        {"morePatternTests", [&] { morePatternTests(); }},
        {"pointRepeatTests", [&] { pointRepeatTests(); }},
        {"viewCameraTests", [&] { viewCameraTests(); }},
        {"shadingTests", [&] { shadingTests(); }},
        {"leftOutTests", [&] { leftOutTests(); }},
        {"patternCountOnWlg1", [&] { patternCountOnWlg1(); }},
        {"fuzzRich", [&] { if (iterations > 0) fuzzRich(iterations, seed + 1); }},
        {"fuzz", [&] { if (iterations > 0) fuzz(iterations, seed); }},
    };
    auto shareOut = [&](const std::string& name, void (*run)(int, int), int of) { for (int k = 0; k < of; ++k) groups.push_back({name + " " + std::to_string(k), [=] { run(k, of); }}); };
    shareOut("partFileScenarios", partFileScenarios, 4);
    shareOut("padBothSides", padBothSides, 2);
    shareOut("fullSizeFillets", fullSizeFillets, 8);
    shareOut("rebuildCacheTests", rebuildCacheTests, 24);
    int part = 0, parts = 1;
    if (const char* split = std::getenv("ANVIL_TESTPART")) if (std::sscanf(split, "%d/%d", &part, &parts) != 2 || parts < 1 || part < 0 || part >= parts) { std::printf("ANVIL_TESTPART is k/n, with k from 0 to n-1\n"); return 2; }
    for (size_t i = 0; i < groups.size(); ++i) {
        if ((int)(i % parts) != part) continue;
        const auto from = std::chrono::steady_clock::now();
        groups[i].second();
        if (parts > 1) std::printf("[T] %s: %.1f s\n", groups[i].first.c_str(), std::chrono::duration<double>(std::chrono::steady_clock::now() - from).count());
    }
    {
        std::printf("[P] Pattern copies in one boolean: %d parts with a pattern, %d differ, %d with the same shape but another mesh\n", g_patternParts, g_patternDiffers, g_patternMeshDiffers);
        check(g_patternDiffers == 0, "patterns: adding the copies at once gives what adding them one by one did");
    }
    std::printf("\nRESULT: %d passed, %d failed\n", g_pass, g_fail);
    return g_fail ? 1 : 0;
}
