#include "mesher.h"

#include <BRepAdaptor_Curve.hxx>
#include <GeomAPI_ProjectPointOnSurf.hxx>
#include <GeomAPI_ProjectPointOnCurve.hxx>
#include <Geom_Curve.hxx>
#include <gp_Circ.hxx>
#include <Adaptor3d_Curve.hxx>
#include <chrono>
#include <BRepAdaptor_Surface.hxx>
#include <BRepBndLib.hxx>
#include <Bnd_Box.hxx>
#include <gp_Lin.hxx>
#include <gp_Sphere.hxx>
#include <BRepTools.hxx>
#include <BRepTools_WireExplorer.hxx>
#include <BRep_Tool.hxx>
#include <ElSLib.hxx>
#include <functional>
#include <Geom2d_Curve.hxx>
#include <Standard_Failure.hxx>
#include <TopExp.hxx>
#include <TopExp_Explorer.hxx>
#include <TopTools_DataMapOfShapeInteger.hxx>
#include <TopTools_IndexedDataMapOfShapeListOfShape.hxx>
#include <TopTools_IndexedMapOfShape.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Vertex.hxx>
#include <TopoDS_Wire.hxx>
#include <gp_Cone.hxx>
#include <gp_Cylinder.hxx>
#include <gp_Pln.hxx>
#include <gp_Torus.hxx>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>
#include <numeric>
#include <optional>
#include <set>
#include <tuple>

namespace anvil {
namespace {
const double kPi = 3.14159265358979323846;
const double kSnap = 1e-7;
const double kSamePoint = 1e-6; // meters: points closer than this are one, as in the checks' welding

enum class Surf { Plane, Cylinder, Cone, Other };

struct Grid {
    Surf type = Surf::Plane;
    const Feature* feature = nullptr;
    int sides = 0;
    bool sidesExplicit = false;
    double phase = 0; // angle of column 0 in this face's u coordinate
    bool uniform = false; // fillets divide their own range instead of following the world grid
    bool evenCols = false; // a uniform arc a symmetry line meets in its middle: an even count, so a column lies there (findMirrors)
    bool useRows = false;
    bool sphere = false; // unwraps as two discs, one per hemisphere
    bool equatorCut = false;
    bool aligned[2] = {false, false}; // us, vs: taken from a neighbor by alignBlends, replacing the blend's own division
    bool approximate = false;         // a freeform blend aligned to its neighbors
    int follows = -1;                 // the round wall a blend took its lines from (alignBlends)
    double snap[2] = {kSnap, kSnap};  // how close a boundary point must be to count as on a line. An aligned freeform blend needs more,
                                      // because it only approximates the true fillet, so its rims don't quite agree with each other.
    std::vector<double> us, vs, cuts;
    double su = 1, sv = 1;
    bool developable = true;
    bool anchored = false; // a revolve's torus or sphere: columns at fixed angles round its axis, shared like a cylinder's
    // Holes boxed on a wall (setupHoleBoxes): no grid line runs inside a box, so each box is one cell round its hole.
    struct Box { double u0, u1, v0, v1; };
    std::vector<Box> boxes;
    std::set<int> boxedEdges; // the boxed holes' edges: this face's lines add no points to them
    bool inBox(double u, double v) const { for (const Box& b : boxes) if (u > b.u0 + 1e-9 && u < b.u1 - 1e-9 && v > b.v0 + 1e-9 && v < b.v1 - 1e-9) return true; return false; }
};

struct EdgeData {
    TopoDS_Edge edge; // forward
    std::vector<double> ts;
    std::vector<gp_Pnt> pts;
    std::vector<int> faces;
    bool degenerate = false;
    bool isLine = false;
    bool tiny = false; // its ends are one point (joinTinyEdges)
};

struct Node { double x, y, u, v; gp_Pnt p; bool hasP; };

double cross2(double ax, double ay, double bx, double by) { return ax * by - ay * bx; }

// Whether a loop's points all lie on one circle (a millionth of its radius off at most), and its centre and radius: a
// least-squares fit, exact for points on a circle however unevenly they're spread (a seam's extra point).
bool roundLoop(const std::vector<std::pair<double, double>>& pts, double& cx, double& cy, double& r) {
    const size_t n = pts.size();
    if (n < 3) return false;
    double mx = 0, my = 0;
    for (const auto& p : pts) { mx += p.first; my += p.second; }
    mx /= n; my /= n;
    // x² + y² = 2a x + 2b y + c about the mean, solved by its normal equations.
    double sxx = 0, sxy = 0, syy = 0, sxz = 0, syz = 0;
    for (const auto& p : pts) {
        const double x = p.first - mx, y = p.second - my, z = x * x + y * y;
        sxx += x * x; sxy += x * y; syy += y * y; sxz += x * z; syz += y * z;
    }
    const double det = sxx * syy - sxy * sxy;
    if (std::abs(det) < 1e-300) return false;
    const double a = 0.5 * (sxz * syy - syz * sxy) / det, b = 0.5 * (syz * sxx - sxz * sxy) / det;
    cx = mx + a; cy = my + b;
    double sum = 0;
    for (const auto& p : pts) sum += std::hypot(p.first - cx, p.second - cy);
    r = sum / n;
    if (r <= 0) return false;
    for (const auto& p : pts) if (std::abs(std::hypot(p.first - cx, p.second - cy) - r) > 1e-6 * r) return false;
    return true;
}

// Triangulator for one simple polygon, picking the best-shaped ear each time.
// An ear is rejected if any other vertex touches it, which keeps every boundary node in use.
bool earClip(const std::vector<Node>& nodes, std::vector<int> poly, std::vector<std::array<int, 3>>& out) {
    auto xy = [&](int i) { return std::pair<double, double>(nodes[i].x, nodes[i].y); };
    while (poly.size() > 3) {
        int n = (int)poly.size(), best = -1;
        double bestQ = -1;
        for (int i = 0; i < n; ++i) {
            int a = poly[(i + n - 1) % n], b = poly[i], c = poly[(i + 1) % n];
            auto [ax, ay] = xy(a); auto [bx, by] = xy(b); auto [cx, cy] = xy(c);
            double area = cross2(bx - ax, by - ay, cx - ax, cy - ay);
            if (area <= 1e-12) continue;
            bool blocked = false;
            for (int j = 0; j < n && !blocked; ++j) {
                int p = poly[j];
                if (p == a || p == b || p == c) continue;
                auto [px, py] = xy(p);
                // Copies of one point, such as a cone tip or a pole, don't block their own corner.
                if ((std::abs(px - ax) < 1e-10 && std::abs(py - ay) < 1e-10) || (std::abs(px - bx) < 1e-10 && std::abs(py - by) < 1e-10) ||
                    (std::abs(px - cx) < 1e-10 && std::abs(py - cy) < 1e-10)) continue;
                double d1 = cross2(bx - ax, by - ay, px - ax, py - ay);
                double d2 = cross2(cx - bx, cy - by, px - bx, py - by);
                double d3 = cross2(ax - cx, ay - cy, px - cx, py - cy);
                if (d1 >= -1e-12 && d2 >= -1e-12 && d3 >= -1e-12) blocked = true;
            }
            if (blocked) continue;
            double e = std::hypot(bx - ax, by - ay), f = std::hypot(cx - bx, cy - by), g = std::hypot(ax - cx, ay - cy);
            double q = area / (e * e + f * f + g * g);
            if (q > bestQ) { bestQ = q; best = i; }
        }
        // Chords of a curved boundary can cross in surface space, leaving no clean ear. Clipping any
        // vertex still keeps the polygon a disc, so the mesh stays closed. Folds show up in checkMesh.
        if (best < 0) {
            double bestArea = -1e300;
            for (int i = 0; i < n; ++i) {
                auto [ax, ay] = xy(poly[(i + n - 1) % n]); auto [bx, by] = xy(poly[i]); auto [cx, cy] = xy(poly[(i + 1) % n]);
                double area = cross2(bx - ax, by - ay, cx - ax, cy - ay);
                if (area > bestArea) { bestArea = area; best = i; }
            }
        }
        out.push_back({poly[(best + n - 1) % n], poly[best], poly[(best + 1) % n]});
        poly.erase(poly.begin() + best);
    }
    if (poly.size() == 3) out.push_back({poly[0], poly[1], poly[2]});
    return true;
}

bool segCross(const Node& a, const Node& b, const Node& c, const Node& d) {
    double d1 = cross2(b.x - a.x, b.y - a.y, c.x - a.x, c.y - a.y);
    double d2 = cross2(b.x - a.x, b.y - a.y, d.x - a.x, d.y - a.y);
    double d3 = cross2(d.x - c.x, d.y - c.y, a.x - c.x, a.y - c.y);
    double d4 = cross2(d.x - c.x, d.y - c.y, b.x - c.x, b.y - c.y);
    return d1 * d2 <= 0 && d3 * d4 <= 0;
}

// Whether a bridge from loop[i] toward node b starts into the face: inside the corner its two edges make there, the
// face lying left of them (an outer loop counter-clockwise, a hole clockwise).
bool startsInside(const std::vector<Node>& nodes, const std::vector<int>& loop, int i, int b) {
    const int n = (int)loop.size();
    const Node& p = nodes[loop[(i + n - 1) % n]]; const Node& a = nodes[loop[i]]; const Node& q = nodes[loop[(i + 1) % n]]; const Node& t = nodes[b];
    auto left = [](const Node& u, const Node& v, const Node& w) { return cross2(v.x - u.x, v.y - u.y, w.x - u.x, w.y - u.y); };
    if (left(a, q, p) >= 0) return left(a, t, p) > 0 && left(t, a, q) > 0; // a convex corner
    return !(left(a, t, q) >= 0 && left(t, a, p) >= 0);                    // a reflex one
}

// Joins a hole to its outer loop with the shortest bridge that crosses nothing. A bridge also has to leave both loops
// into the face: where an earlier bridge already landed on a corner, the corner shows twice, and only one of its copies
// faces the new hole. Joining at the other folded the polygon over the notch beside it (an 8's waist, two holes on one
// corner). Without any such bridge, the shortest that crosses nothing still joins it, as before.
bool bridgeHole(const std::vector<Node>& nodes, std::vector<int>& outer, const std::vector<int>& hole,
                const std::vector<std::vector<int>>& allHoles) {
    double best = 1e300;
    int bi = -1, bj = -1;
    auto clear = [&](int a, int b, const std::vector<int>& loop) {
        int n = (int)loop.size();
        for (int k = 0; k < n; ++k) {
            int c = loop[k], d = loop[(k + 1) % n];
            if (c == a || c == b || d == a || d == b) continue;
            if (segCross(nodes[a], nodes[b], nodes[c], nodes[d])) return false;
        }
        return true;
    };
    for (const bool cone : {true, false}) {
        for (int i = 0; i < (int)outer.size(); ++i)
            for (int j = 0; j < (int)hole.size(); ++j) {
                int a = outer[i], b = hole[j];
                double dist = std::hypot(nodes[a].x - nodes[b].x, nodes[a].y - nodes[b].y);
                if (dist >= best) continue;
                if (cone && (!startsInside(nodes, outer, i, b) || !startsInside(nodes, hole, j, a))) continue;
                bool ok = clear(a, b, outer) && clear(a, b, hole);
                for (const auto& h : allHoles) ok = ok && clear(a, b, h);
                if (ok) { best = dist; bi = i; bj = j; }
            }
        if (bi >= 0) break;
    }
    if (bi < 0) return false;
    std::vector<int> merged(outer.begin(), outer.begin() + bi + 1);
    for (size_t k = 0; k <= hole.size(); ++k) merged.push_back(hole[(bj + k) % hole.size()]);
    merged.insert(merged.end(), outer.begin() + bi, outer.end());
    outer = merged;
    return true;
}

double cycleArea(const std::vector<Node>& nodes, const std::vector<int>& c) {
    double a = 0;
    for (size_t i = 0; i < c.size(); ++i) {
        const Node& p = nodes[c[i]]; const Node& q = nodes[c[(i + 1) % c.size()]];
        a += p.x * q.y - q.x * p.y;
    }
    return a * 0.5;
}

// A ring between two loops is joined directly, walking both around together. Matching loops give
// a clean strip that merges into one quad per side; different counts give an even fan. Returns
// false, leaving out untouched, unless the strip covers exactly the ring with no folded triangle.
bool zipRing(const std::vector<Node>& nodes, const std::vector<int>& outer, const std::vector<int>& holeLoop, std::vector<std::array<int, 3>>& out) {
    std::vector<int> inner(holeLoop.rbegin(), holeLoop.rend()); // the hole runs clockwise; walk it the same way as the outer loop
    const int n = (int)outer.size(), k = (int)inner.size();
    if (n < 3 || k < 3) return false;
    double cx = 0, cy = 0;
    for (int h : inner) { cx += nodes[h].x; cy += nodes[h].y; }
    cx /= k; cy /= k;
    auto angleOf = [&](int node) { return std::atan2(nodes[node].y - cy, nodes[node].x - cx); };
    // Start at the pair of points that face each other most directly, so matching loops line up.
    int si = 0, sj = 0;
    double best = 1e300;
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < k; ++j) {
            double d = std::hypot(nodes[outer[i]].x - nodes[inner[j]].x, nodes[outer[i]].y - nodes[inner[j]].y);
            if (d < best - 1e-9) { best = d; si = i; sj = j; }
        }
    const double start = angleOf(inner[sj]);
    auto progress = [&](int node, double last) {
        double a = angleOf(node) - start;
        while (a < last - 1e-9) a += 2 * kPi;
        return a;
    };
    std::vector<std::array<int, 3>> strip;
    int i = 0, j = 0;
    double angO = 0, angI = 0;
    while (i < n || j < k) {
        int o0 = outer[(si + i) % n], o1 = outer[(si + i + 1) % n], h0 = inner[(sj + j) % k], h1 = inner[(sj + j + 1) % k];
        double nextO = i < n ? progress(o1, angO) : 1e300, nextI = j < k ? progress(h1, angI) : 1e300;
        if (i == n - 1) nextO = std::max(nextO, 2 * kPi);
        if (j == k - 1) nextI = std::max(nextI, 2 * kPi);
        if (nextO < nextI - 1e-9 || (std::abs(nextO - nextI) <= 1e-9 && i <= j && i < n)) {
            strip.push_back({o0, o1, h0});
            angO = nextO; ++i;
        } else {
            strip.push_back({o0, h1, h0});
            angI = nextI; ++j;
        }
    }
    double area = 0;
    for (const auto& t : strip) {
        const Node& a = nodes[t[0]]; const Node& b = nodes[t[1]]; const Node& c = nodes[t[2]];
        double s = 0.5 * cross2(b.x - a.x, b.y - a.y, c.x - a.x, c.y - a.y);
        if (s <= 1e-12) return false;
        area += s;
    }
    double expected = cycleArea(nodes, outer) - cycleArea(nodes, inner);
    if (std::abs(area - expected) > 1e-7 * std::max(1.0, std::abs(expected))) return false;
    out.insert(out.end(), strip.begin(), strip.end());
    return true;
}

bool pointInLoops(const std::vector<std::vector<int>>& loops, const std::vector<Node>& nodes, double x, double y) {
    bool in = false;
    for (const auto& l : loops)
        for (size_t i = 0; i < l.size(); ++i) {
            const Node& a = nodes[l[i]]; const Node& b = nodes[l[(i + 1) % l.size()]];
            if ((a.y > y) != (b.y > y) && x < a.x + (y - a.y) / (b.y - a.y) * (b.x - a.x)) in = !in;
        }
    return in;
}

// The angle turning counter-clockwise from direction a to direction b, in [0, 2 pi).
double turnCcw(double ax, double ay, double bx, double by) {
    double t = std::atan2(cross2(ax, ay, bx, by), ax * bx + ay * by);
    if (t < 0) t += 2 * kPi;
    return t;
}

// A face with several holes is cut into one cell per hole, so each gets a ring of its own, as a hole pattern is modelled
// by hand: each cell is the outline cut by the lines halfway between its hole's middle and every other's (its Voronoi
// cell). A cell corner lies on the outline (segment `seg`, fraction `w`; an outline point itself at w = 0) or inside,
// where cuts meet (seg = -1). Side k runs from corner k to k + 1, along the outline (cut[k] = -1) or along the cut
// toward hole cut[k]. Returns false when a cell isn't one simple piece holding its whole hole, as a strongly bent
// outline can give; the face is then meshed without cells.
struct CellCorner { double x, y; int seg; double w; };
struct HoleCell { std::vector<CellCorner> corners; std::vector<int> cut; };
bool holeCells(const std::vector<std::pair<double, double>>& outer, const std::vector<std::vector<std::pair<double, double>>>& holes, std::vector<HoleCell>& cells) {
    cells.clear();
    const int nh = (int)holes.size();
    std::vector<std::pair<double, double>> mid(nh);
    double scale = 0;
    for (const auto& p : outer) scale = std::max({scale, std::abs(p.first), std::abs(p.second)});
    for (int h = 0; h < nh; ++h) {
        double x = 0, y = 0;
        for (const auto& p : holes[h]) { x += p.first; y += p.second; }
        mid[h] = {x / holes[h].size(), y / holes[h].size()};
    }
    const double eps = 1e-12 * std::max(scale * scale, 1e-300);
    for (int h = 0; h < nh; ++h) {
        HoleCell cell;
        for (int i = 0; i < (int)outer.size(); ++i) { cell.corners.push_back({outer[i].first, outer[i].second, i, 0}); cell.cut.push_back(-1); }
        for (int o = 0; o < nh && !cell.corners.empty(); ++o) {
            if (o == h) continue;
            // Kept: the points nearer hole h's middle than hole o's.
            const double nx = mid[o].first - mid[h].first, ny = mid[o].second - mid[h].second;
            const double mx = 0.5 * (mid[o].first + mid[h].first), my = 0.5 * (mid[o].second + mid[h].second);
            auto side = [&](const CellCorner& c) { return (c.x - mx) * nx + (c.y - my) * ny; };
            HoleCell next;
            const int n = (int)cell.corners.size();
            for (int k = 0; k < n; ++k) {
                const CellCorner& P = cell.corners[k]; const CellCorner& Q = cell.corners[(k + 1) % n];
                const double fp = side(P), fq = side(Q);
                const bool pin = fp <= eps, qin = fq <= eps;
                auto cross = [&] {
                    const double t = fp / (fp - fq);
                    CellCorner X{P.x + t * (Q.x - P.x), P.y + t * (Q.y - P.y), -1, 0};
                    if (cell.cut[k] < 0) { X.seg = P.seg; X.w = P.w + t * ((Q.seg == P.seg ? Q.w : 1.0) - P.w); }
                    return X;
                };
                if (pin) { next.corners.push_back(P); next.cut.push_back(cell.cut[k]); }
                if (pin && !qin) { next.corners.push_back(cross()); next.cut.push_back(o); }
                if (!pin && qin) { next.corners.push_back(cross()); next.cut.push_back(cell.cut[k]); }
            }
            cell = next;
            // A cut through an outline point makes it twice: one copy goes, with the side that has length, and the
            // outline position of whichever copy has one.
            for (size_t k = 0; cell.corners.size() > 1 && k < cell.corners.size();) {
                const size_t n2 = (k + 1) % cell.corners.size();
                CellCorner& a = cell.corners[k]; const CellCorner& b = cell.corners[n2];
                if (std::hypot(a.x - b.x, a.y - b.y) > 1e-9 * std::max(scale, 1e-300)) { ++k; continue; }
                if (a.seg < 0 && b.seg >= 0) { a.seg = b.seg; a.w = b.w; }
                cell.cut[k] = cell.cut[n2];
                cell.corners.erase(cell.corners.begin() + n2);
                cell.cut.erase(cell.cut.begin() + n2);
                if (n2 < k) --k;
            }
        }
        if (cell.corners.size() < 3) return false;
        // The whole hole inside the cell, and the cell one simple piece.
        for (const auto& p : holes[h])
            for (int o = 0; o < nh; ++o) {
                if (o == h) continue;
                const double nx = mid[o].first - mid[h].first, ny = mid[o].second - mid[h].second;
                if ((p.first - 0.5 * (mid[o].first + mid[h].first)) * nx + (p.second - 0.5 * (mid[o].second + mid[h].second)) * ny >= -eps) { if (std::getenv("ANVIL_QDEBUG")) std::printf("holeCells: hole %d crosses the cut to %d\n", h, o); return false; }
            }
        const int n = (int)cell.corners.size();
        for (int a = 0; a < n; ++a)
            for (int b = a + 2; b < n; ++b) {
                if (a == 0 && b == n - 1) continue;
                const CellCorner& A = cell.corners[a]; const CellCorner& B = cell.corners[(a + 1) % n];
                const CellCorner& C = cell.corners[b]; const CellCorner& D = cell.corners[(b + 1) % n];
                const double d1 = cross2(B.x - A.x, B.y - A.y, C.x - A.x, C.y - A.y), d2 = cross2(B.x - A.x, B.y - A.y, D.x - A.x, D.y - A.y);
                const double d3 = cross2(D.x - C.x, D.y - C.y, A.x - C.x, A.y - C.y), d4 = cross2(D.x - C.x, D.y - C.y, B.x - C.x, B.y - C.y);
                const double tiny = 1e-12 * std::max(scale * scale, 1e-300);
                bool meet;
                if (std::abs(d1) <= tiny && std::abs(d2) <= tiny) { // in one line: they meet only if they overlap along it
                    const double dx = B.x - A.x, dy = B.y - A.y, l = dx * dx + dy * dy;
                    const double tc = ((C.x - A.x) * dx + (C.y - A.y) * dy) / std::max(l, 1e-300), td = ((D.x - A.x) * dx + (D.y - A.y) * dy) / std::max(l, 1e-300);
                    meet = std::max(tc, td) > 1e-9 && std::min(tc, td) < 1 - 1e-9;
                } else meet = d1 * d2 <= 0 && d3 * d4 <= 0;
                if (meet) { if (std::getenv("ANVIL_QDEBUG")) std::printf("holeCells: cell %d isn't one simple piece\n", h); return false; }
            }
        cells.push_back(cell);
    }
    return true;
}

// The lines a hole sends across its cell: from each hole point, walked counter-clockwise (holes run clockwise), a ray
// square to the hole into the material, to the cell's outline (side, and fraction u along it). Then each cell corner
// takes the nearest ray still free, the corners where the cell turns most first, so a square's corners get the
// diagonals; the rays left are where new points belong. Returns false if a ray meets the hole again first, or the rays
// don't go round the cell once in order, which would cross lines.
struct CellRay { int side; double u, at; int corner; }; // at: position round the cell; corner: the one that took it, or -1
bool cellRays(const std::vector<std::pair<double, double>>& hole, const HoleCell& cell, std::vector<CellRay>& rays) {
    rays.clear();
    const int nh = (int)hole.size(), nc = (int)cell.corners.size();
    std::vector<double> len(nc), at(nc + 1, 0);
    for (int k = 0; k < nc; ++k) {
        const CellCorner& a = cell.corners[k]; const CellCorner& b = cell.corners[(k + 1) % nc];
        len[k] = std::hypot(b.x - a.x, b.y - a.y);
        at[k + 1] = at[k] + len[k];
    }
    const double perimeter = at[nc];
    if (perimeter <= 0 || nh < 3) return false;
    auto hit = [](double px, double py, double nx, double ny, double x0, double y0, double x1, double y1, double& along, double& w) {
        const double dx = x1 - x0, dy = y1 - y0, den = cross2(nx, ny, dx, dy);
        if (std::abs(den) < 1e-300) return false;
        const double rx = x0 - px, ry = y0 - py;
        along = cross2(rx, ry, dx, dy) / den;
        w = cross2(rx, ry, nx, ny) / den;
        return along > 0 && w >= 0 && w <= 1;
    };
    for (int step = 0; step < nh; ++step) {
        const int k = (nh - step) % nh, p = (k + nh - 1) % nh, q = (k + 1) % nh;
        const double ax = hole[k].first - hole[p].first, ay = hole[k].second - hole[p].second, bx = hole[q].first - hole[k].first, by = hole[q].second - hole[k].second;
        const double la = std::hypot(ax, ay), lb = std::hypot(bx, by);
        if (la <= 0 || lb <= 0) return false;
        double nx = -ay / la - by / lb, ny = ax / la + bx / lb; // left of the hole's direction: into the material
        const double ln = std::hypot(nx, ny);
        if (ln <= 1e-12) return false;
        nx /= ln; ny /= ln;
        double best = 1e300, along, w;
        CellRay ray{-1, 0, 0, -1};
        for (int s = 0; s < nc; ++s) {
            const CellCorner& a = cell.corners[s]; const CellCorner& b = cell.corners[(s + 1) % nc];
            if (hit(hole[k].first, hole[k].second, nx, ny, a.x, a.y, b.x, b.y, along, w) && along < best) { best = along; ray = {s, w, at[s] + w * len[s], -1}; }
        }
        if (ray.side < 0) return false;
        for (int s = 0; s < nh; ++s) {
            if (s == k || (s + 1) % nh == k) continue;
            if (hit(hole[k].first, hole[k].second, nx, ny, hole[s].first, hole[s].second, hole[(s + 1) % nh].first, hole[(s + 1) % nh].second, along, w) && along < best) return false;
        }
        rays.push_back(ray);
    }
    double turned = 0;
    for (int i = 0; i < nh; ++i) {
        double step = rays[(i + 1) % nh].at - rays[i].at;
        if (step <= 0) step += perimeter;
        if (step <= 1e-12 * perimeter || step >= perimeter) return false;
        turned += step;
    }
    if (std::abs(turned - perimeter) > 1e-6 * perimeter) return false;
    std::vector<std::pair<double, int>> order; // the corners by how sharply the cell turns there, sharpest first
    for (int k = 0; k < nc; ++k) {
        const CellCorner& p = cell.corners[(k + nc - 1) % nc]; const CellCorner& c = cell.corners[k]; const CellCorner& n = cell.corners[(k + 1) % nc];
        const double ax = c.x - p.x, ay = c.y - p.y, bx = n.x - c.x, by = n.y - c.y;
        const double turn = std::abs(std::atan2(cross2(ax, ay, bx, by), ax * bx + ay * by));
        order.push_back({turn > 30 * kPi / 180 ? -turn : 0.0, k});
    }
    std::stable_sort(order.begin(), order.end());
    auto cyclic = [&](double a, double b) { const double d = std::abs(a - b); return std::min(d, perimeter - d); };
    for (const auto& [turn, k] : order) {
        int best = -1;
        for (int r = 0; r < nh; ++r) if (rays[r].corner < 0 && (best < 0 || cyclic(rays[r].at, at[k]) < cyclic(rays[best].at, at[k]))) best = r;
        if (best >= 0) rays[best].corner = k;
    }
    return true;
}

// The quads between an outline (counter-clockwise) and the one hole it holds (clockwise), walking both round together
// from their nearest pair of points: each step a plain quad (one segment of each loop), or, where one loop has more
// points, a quad with three corners on that loop and one on the other (a fan). The steps are chosen together, by
// dynamic programming, for the squarest quads and the shortest joins; a quad with one corner a little past straight is
// allowed at a price, never a folded one. When one count is odd and the other even no all-quad ring exists: given
// `tris`, one step may then be a triangle, wherever it costs least. Returns false, leaving the outputs alone, if no
// ring fits or its quads would lie over each other.
bool ringLadder(const std::vector<Node>& nodes, const std::vector<int>& outer, const std::vector<int>& hole, std::vector<std::array<int, 4>>& quads,
                std::vector<std::array<int, 3>>* tris = nullptr) {
    const int no = (int)outer.size(), nh = (int)hole.size();
    const int odd = (no + nh) % 2;
    if (no < 2 || nh < 2 || (odd && !tris)) return false;
    const std::vector<int> inner(hole.rbegin(), hole.rend()); // the same way round as the outline
    int so = 0, si = 0;
    double best = 1e300;
    for (int i = 0; i < no; ++i)
        for (int j = 0; j < nh; ++j) {
            const double d = std::hypot(nodes[outer[i]].x - nodes[inner[j]].x, nodes[outer[i]].y - nodes[inner[j]].y);
            if (d < best - 1e-12) { best = d; so = i; si = j; }
        }
    auto O = [&](int i) { return outer[(so + i) % no]; };
    auto I = [&](int j) { return inner[(si + j) % nh]; };
    double spacing = 0;
    for (int i = 0; i < no; ++i) spacing += std::hypot(nodes[O(i + 1)].x - nodes[O(i)].x, nodes[O(i + 1)].y - nodes[O(i)].y);
    for (int j = 0; j < nh; ++j) spacing += std::hypot(nodes[I(j + 1)].x - nodes[I(j)].x, nodes[I(j + 1)].y - nodes[I(j)].y);
    spacing /= no + nh;
    const double inf = 1e300;
    // How far a polygon is from square corners; a corner past straight costs more, a folded polygon can't be used.
    auto cost = [&](const int* q, int n) {
        double c = 0, area = 0;
        int reflex = 0;
        for (int k = 0; k < n; ++k) {
            const Node& p = nodes[q[(k + n - 1) % n]]; const Node& v = nodes[q[k]]; const Node& w = nodes[q[(k + 1) % n]];
            const double ax = v.x - p.x, ay = v.y - p.y, bx = w.x - v.x, by = w.y - v.y, la = std::hypot(ax, ay), lb = std::hypot(bx, by);
            if (la <= 0 || lb <= 0) return inf;
            const double cr = cross2(ax, ay, bx, by) / (la * lb);
            if (cr <= 1e-9) { ++reflex; c += 2 + 4 * std::abs(cr); }
            else c += n == 4 ? std::abs((ax * bx + ay * by) / (la * lb)) : 0;
            area += v.x * w.y - w.x * v.y;
        }
        if (area <= 0 || reflex > (n == 4 ? 1 : 0)) return inf;
        if (n == 3) { // the one triangle goes where it's best shaped: 1 for an even one, toward 0 for a sliver
            double sq = 0;
            for (int k = 0; k < 3; ++k) { const Node& a = nodes[q[k]]; const Node& b = nodes[q[(k + 1) % 3]]; sq += (b.x - a.x) * (b.x - a.x) + (b.y - a.y) * (b.y - a.y); }
            c += 4 * (1 - std::min(1.0, 2 * std::sqrt(3.0) * 0.5 * area / std::max(sq, 1e-300) * 2));
        }
        if (n == 4) { // one piece: one of its diagonals splits it into two unfolded triangles
            auto a3 = [&](int x, int y, int z) { return cross2(nodes[y].x - nodes[x].x, nodes[y].y - nodes[x].y, nodes[z].x - nodes[x].x, nodes[z].y - nodes[x].y); };
            if (!(a3(q[0], q[1], q[2]) > 0 && a3(q[0], q[2], q[3]) > 0) && !(a3(q[1], q[2], q[3]) > 0 && a3(q[1], q[3], q[0]) > 0)) return inf;
        }
        return c;
    };
    // dp[i][j][t]: the cheapest way to i outline and j hole points, t triangles used so far.
    std::vector<double> dp((no + 1) * (nh + 1) * 2, inf);
    std::vector<char> how(dp.size(), 0);
    auto at = [&](int i, int j, int t) { return ((size_t)i * (nh + 1) + j) * 2 + t; };
    dp[at(0, 0, 0)] = 0;
    for (int i = 0; i <= no; ++i)
        for (int j = 0; j <= nh; ++j)
            for (int t = 0; t <= odd; ++t) {
                const double here = dp[at(i, j, t)];
                if (here >= inf) continue;
                auto step = [&](int di, int dj, int dt, char kind, std::initializer_list<int> poly, double extra) {
                    if (i + di > no || j + dj > nh || t + dt > odd) return;
                    const std::vector<int> q(poly);
                    const double c = cost(q.data(), (int)q.size());
                    if (c >= inf) return;
                    const double join = std::hypot(nodes[O(i + di)].x - nodes[I(j + dj)].x, nodes[O(i + di)].y - nodes[I(j + dj)].y) / std::max(spacing, 1e-300);
                    const double total = here + c + 0.1 * join + extra;
                    const size_t to = at(i + di, j + dj, t + dt);
                    if (total < dp[to]) { dp[to] = total; how[to] = kind; }
                };
                step(1, 1, 0, 1, {O(i), O(i + 1), I(j + 1), I(j)}, 0);
                step(2, 0, 0, 2, {O(i), O(i + 1), O(i + 2), I(j)}, 0.5);
                step(0, 2, 0, 3, {O(i), I(j + 2), I(j + 1), I(j)}, 0.5);
                if (odd) {
                    step(1, 0, 1, 4, {O(i), O(i + 1), I(j)}, 2);
                    step(0, 1, 1, 5, {O(i), I(j + 1), I(j)}, 2);
                }
            }
    if (dp[at(no, nh, odd)] >= inf) return false;
    std::vector<std::array<int, 4>> found;
    std::vector<std::array<int, 3>> foundTris;
    for (int i = no, j = nh, t = odd; i > 0 || j > 0;) {
        const char k = how[at(i, j, t)];
        if (k == 1) { found.push_back({O(i - 1), O(i), I(j), I(j - 1)}); --i; --j; }
        else if (k == 2) { found.push_back({O(i - 2), O(i - 1), O(i), I(j)}); i -= 2; }
        else if (k == 3) { found.push_back({O(i), I(j), I(j - 1), I(j - 2)}); j -= 2; }
        else if (k == 4) { foundTris.push_back({O(i - 1), O(i), I(j)}); --i; --t; }
        else if (k == 5) { foundTris.push_back({O(i), I(j), I(j - 1)}); --j; --t; }
        else return false;
    }
    // Unfolded quads can still lie over each other where the joins cross; then their areas add up to more than the ring.
    double sum = 0;
    for (const auto& q : found) sum += cycleArea(nodes, std::vector<int>(q.begin(), q.end()));
    for (const auto& q : foundTris) sum += cycleArea(nodes, std::vector<int>(q.begin(), q.end()));
    const double ring = cycleArea(nodes, outer) + cycleArea(nodes, hole);
    if (std::abs(sum - ring) > 1e-9 * std::max(std::abs(ring), 1e-300)) return false;
    quads.insert(quads.end(), found.rbegin(), found.rend());
    if (tris) tris->insert(tris->end(), foundTris.begin(), foundTris.end());
    return true;
}

// The quads between two chains of points running the same way, `lower` with the region above it and `upper` above,
// both from the region's left side to its right: the open form of ringLadder, the same steps (plain quads, fans where
// the counts differ, one triangle at most when `tris` is given and the total is odd), from the first points' join to
// the last points'. Returns false, leaving the outputs alone, if nothing fits unfolded.
bool stripLadder(const std::vector<Node>& nodes, const std::vector<int>& lower, const std::vector<int>& upper, std::vector<std::array<int, 4>>& quads,
                 std::vector<std::array<int, 3>>* tris = nullptr) {
    const int n = (int)lower.size() - 1, m = (int)upper.size() - 1;
    const int odd = (n + m) % 2;
    if (n < 0 || m < 0 || (odd && !tris)) return false;
    const double inf = 1e300;
    auto cost = [&](const std::vector<int>& q) {
        const int k = (int)q.size();
        double c = 0, area = 0, sq = 0;
        int reflex = 0;
        for (int i = 0; i < k; ++i) {
            const Node& p = nodes[q[(i + k - 1) % k]]; const Node& v = nodes[q[i]]; const Node& w = nodes[q[(i + 1) % k]];
            const double ax = v.x - p.x, ay = v.y - p.y, bx = w.x - v.x, by = w.y - v.y, la = std::hypot(ax, ay), lb = std::hypot(bx, by);
            if (la <= 0 || lb <= 0) return inf;
            const double cr = cross2(ax, ay, bx, by) / (la * lb);
            if (cr <= 1e-9) { ++reflex; c += 2 + 4 * std::abs(cr); }
            else if (k == 4) c += std::abs((ax * bx + ay * by) / (la * lb));
            area += v.x * w.y - w.x * v.y;
            sq += lb * lb;
        }
        if (area <= 0 || reflex > (k == 4 ? 1 : 0)) return inf;
        if (k == 3) c += 4 * (1 - std::min(1.0, 2 * std::sqrt(3.0) * area / std::max(sq, 1e-300)));
        return c;
    };
    // State: points used along each chain, triangles used, and which chain's point the last step fanned round (0 none, 1
    // the upper's, 2 the lower's): fanning round the same point again costs more, so fans spread out instead of piling
    // onto one point (a strip of 20 against 3 made a fan of 18).
    std::vector<double> dp((n + 1) * (m + 1) * 2 * 3, inf);
    std::vector<char> how(dp.size(), 0), came(dp.size(), 0);
    auto at = [&](int i, int j, int t, int p) { return (((size_t)i * (m + 1) + j) * 2 + t) * 3 + p; };
    dp[at(0, 0, 0, 0)] = 0;
    for (int i = 0; i <= n; ++i)
        for (int j = 0; j <= m; ++j)
            for (int t = 0; t <= odd; ++t)
                for (int p = 0; p < 3; ++p) {
                const double here = dp[at(i, j, t, p)];
                if (here >= inf) continue;
                // A step takes di points along the lower chain and dj along the upper; its polygon runs along the lower
                // chain, across, and back along the upper, without repeats where the chains meet (a strip whose chains
                // join at a point at each end, like a lens, starts and ends with a step two along one and one along the
                // other). Four corners make a quad; three, the one triangle an odd count allows.
                for (int di = 0; di <= 2; ++di)
                    for (int dj = 0; dj <= 2; ++dj) {
                        if (di + dj == 0 || i + di > n || j + dj > m) continue;
                        std::vector<int> q;
                        for (int k = 0; k <= di; ++k) q.push_back(lower[i + k]);
                        for (int k = dj; k >= 0; --k) if (q.back() != upper[j + k] && (k > 0 || upper[j] != q.front())) q.push_back(upper[j + k]);
                        if (q.size() == 4 || (q.size() == 3 && odd && t == 0)) {
                            const int dt = q.size() == 3 ? 1 : 0;
                            const double c = cost(q);
                            if (c >= inf) continue;
                            const int pivot = dj == 0 ? 1 : di == 0 ? 2 : 0;
                            const double extra = (dt ? 2 : (di == 1 && dj == 1 ? 0 : 0.5)) + (pivot != 0 && pivot == p ? 3 : 0);
                            const size_t to = at(i + di, j + dj, t + dt, pivot);
                            if (here + c + extra < dp[to]) { dp[to] = here + c + extra; how[to] = (char)(1 + di * 3 + dj); came[to] = (char)p; }
                        }
                    }
                }
    int last = -1;
    for (int p = 0; p < 3; ++p) if (dp[at(n, m, odd, p)] < inf && (last < 0 || dp[at(n, m, odd, p)] < dp[at(n, m, odd, last)])) last = p;
    if (last < 0) return false;
    std::vector<std::array<int, 4>> found;
    std::vector<std::array<int, 3>> foundTris;
    for (int i = n, j = m, t = odd, p = last; i > 0 || j > 0;) {
        const size_t here = at(i, j, t, p);
        const int k = how[here] - 1;
        if (k < 0) return false;
        const int di = k / 3, dj = k % 3;
        p = came[here];
        i -= di; j -= dj;
        std::vector<int> q;
        for (int s = 0; s <= di; ++s) q.push_back(lower[i + s]);
        for (int s = dj; s >= 0; --s) if (q.back() != upper[j + s] && (s > 0 || upper[j] != q.front())) q.push_back(upper[j + s]);
        if (q.size() == 4) found.push_back({q[0], q[1], q[2], q[3]});
        else { foundTris.push_back({q[0], q[1], q[2]}); --t; }
    }
    quads.insert(quads.end(), found.rbegin(), found.rend());
    if (tris) tris->insert(tris->end(), foundTris.begin(), foundTris.end());
    return true;
}

// A strip between two chains whose counts differ a lot, as a cut edge against the few grid lines it crosses: rows
// between them, each at most halving the count of the one before (20, 10, 5, 3), so every transition is a gentle one,
// each row a stripLadder. A row's points sit at the same fractions along both chains, blended by how far across it is;
// where the chains meet at a point, every row meets there too. Counts within about twice of each other need no rows.
bool stripRows(std::vector<Node>& nodes, const std::function<int(double, double)>& newNode, const std::vector<int>& lower, const std::vector<int>& upper,
               std::vector<std::array<int, 4>>& quads, std::vector<std::array<int, 3>>* tris = nullptr) {
    const int n = (int)lower.size() - 1, m = (int)upper.size() - 1;
    if (n < 1 || m < 1) return false;
    if (std::max(n, m) <= 2 * std::min(n, m) + 2) return stripLadder(nodes, lower, upper, quads, tris);
    // Rows need room: no more of them than the strip is wide in the denser chain's spacing, or they'd only add slivers.
    const std::vector<int>& dense = n > m ? lower : upper;
    const std::vector<int>& sparse = n > m ? upper : lower;
    double spacing = 0, width = 0;
    for (size_t k = 1; k < dense.size(); ++k) spacing += std::hypot(nodes[dense[k]].x - nodes[dense[k - 1]].x, nodes[dense[k]].y - nodes[dense[k - 1]].y);
    spacing /= std::max<size_t>(1, dense.size() - 1);
    for (int a : dense) {
        double near = 1e300;
        for (size_t k = 1; k < sparse.size(); ++k) { // distance to the other chain's segments
            const Node& p = nodes[sparse[k - 1]]; const Node& q = nodes[sparse[k]]; const Node& v = nodes[a];
            const double dx = q.x - p.x, dy = q.y - p.y, l = dx * dx + dy * dy, w = l > 0 ? std::clamp(((v.x - p.x) * dx + (v.y - p.y) * dy) / l, 0.0, 1.0) : 0;
            near = std::min(near, std::hypot(v.x - p.x - w * dx, v.y - p.y - w * dy));
        }
        width = std::max(width, near);
    }
    // Where the chains meet at a point (a lens), rows all converge on its tips, which makes slivers there: worth it only when
    // one ladder would have to fan more than two extra segments round each point of the sparser chain.
    const bool lens = lower.front() == upper.front() || lower.back() == upper.back();
    const double fansEach = (double)(std::max(n, m) - std::min(n, m)) / (std::min(n, m) + 1);
    if (width < 1.5 * spacing || (lens && fansEach <= 2)) return stripLadder(nodes, lower, upper, quads, tris);
    std::vector<int> counts{n};
    while (true) { // from the lower chain's count to the upper's, at most halving, the lower's parity kept until the end
        const int c = counts.back();
        if (std::max(c, m) <= 2 * std::min(c, m) + 2) break;
        int next = c > m ? (c + 1) / 2 : c * 2;
        if ((next - n) % 2 != 0) next += c > m ? 1 : -1;
        if (next == c) break;
        counts.push_back(next);
    }
    counts.push_back(m);
    auto along = [&](const std::vector<int>& chain, double f) {
        std::vector<double> run{0};
        for (size_t k = 1; k < chain.size(); ++k) run.push_back(run.back() + std::hypot(nodes[chain[k]].x - nodes[chain[k - 1]].x, nodes[chain[k]].y - nodes[chain[k - 1]].y));
        const double want = f * run.back();
        size_t k = 1;
        while (k + 1 < chain.size() && run[k] < want) ++k;
        const double span = run[k] - run[k - 1], w = span > 0 ? std::clamp((want - run[k - 1]) / span, 0.0, 1.0) : 0;
        return std::make_pair(nodes[chain[k - 1]].x + w * (nodes[chain[k]].x - nodes[chain[k - 1]].x), nodes[chain[k - 1]].y + w * (nodes[chain[k]].y - nodes[chain[k - 1]].y));
    };
    const int rows = (int)counts.size() - 1;
    std::vector<std::vector<int>> chains{lower};
    for (int k = 1; k < rows; ++k) {
        const double t = (double)k / rows;
        std::vector<int> chain;
        for (int j = 0; j <= counts[k]; ++j) {
            if (j == 0 && lower.front() == upper.front()) { chain.push_back(lower.front()); continue; }
            if (j == counts[k] && lower.back() == upper.back()) { chain.push_back(lower.back()); continue; }
            const auto a = along(lower, (double)j / counts[k]), b = along(upper, (double)j / counts[k]);
            chain.push_back(newNode((1 - t) * a.first + t * b.first, (1 - t) * a.second + t * b.second));
        }
        chains.push_back(chain);
    }
    chains.push_back(upper);
    std::vector<std::array<int, 4>> found;
    std::vector<std::array<int, 3>> foundTris;
    for (size_t k = 0; k + 1 < chains.size(); ++k)
        if (!stripLadder(nodes, chains[k], chains[k + 1], found, k + 2 == chains.size() ? &foundTris : nullptr)) return false;
    quads.insert(quads.end(), found.begin(), found.end());
    if (tris) tris->insert(tris->end(), foundTris.begin(), foundTris.end());
    return true;
}

// The point a fraction f of the way round loop `l` (by length), starting at its point `from`.
std::pair<double, double> alongLoop(const std::vector<Node>& nodes, const std::vector<int>& l, int from, double f) {
    const int n = (int)l.size();
    double total = 0;
    for (int k = 0; k < n; ++k) { const Node& a = nodes[l[(from + k) % n]]; const Node& b = nodes[l[(from + k + 1) % n]]; total += std::hypot(b.x - a.x, b.y - a.y); }
    double want = f * total, run = 0;
    for (int k = 0; k < n; ++k) {
        const Node& a = nodes[l[(from + k) % n]]; const Node& b = nodes[l[(from + k + 1) % n]];
        const double s = std::hypot(b.x - a.x, b.y - a.y);
        if (run + s >= want || k == n - 1) { const double w = s > 0 ? std::clamp((want - run) / s, 0.0, 1.0) : 0; return {a.x + w * (b.x - a.x), a.y + w * (b.y - a.y)}; }
        run += s;
    }
    return {nodes[l[from]].x, nodes[l[from]].y};
}

// A hole joined to its outline by concentric rings, as many as the gap holds at the loops' own spacing, the count
// stepping evenly from the hole's to the outline's: each ring is a ringLadder, so where the counts differ the few fan
// quads that absorb it are spread over every ring instead of piling onto the outline's corners. Each ring's points sit
// the same fraction round as on the hole and outline, blended by how far out the ring is. The counts must be both even
// or both odd. Returns false, leaving `quads` alone, if any ring would fold; the caller then tries one ladder.
bool ringRows(std::vector<Node>& nodes, const std::function<int(double, double)>& newNode, const std::vector<int>& outer, const std::vector<int>& hole,
              std::vector<std::array<int, 4>>& quads, std::vector<std::array<int, 3>>* tris = nullptr) {
    const int no = (int)outer.size(), nh = (int)hole.size();
    if (no < 3 || nh < 3 || ((no + nh) % 2 != 0 && !tris)) return false;
    const std::vector<int> inner(hole.rbegin(), hole.rend()); // counter-clockwise, as the outline
    int so = 0, si = 0;
    double best = 1e300, spacing = 0, gap = 0;
    for (int i = 0; i < no; ++i)
        for (int j = 0; j < nh; ++j) {
            const double d = std::hypot(nodes[outer[i]].x - nodes[inner[j]].x, nodes[outer[i]].y - nodes[inner[j]].y);
            if (d < best - 1e-12) { best = d; so = i; si = j; }
        }
    for (int i = 0; i < no; ++i) spacing += std::hypot(nodes[outer[(i + 1) % no]].x - nodes[outer[i]].x, nodes[outer[(i + 1) % no]].y - nodes[outer[i]].y);
    for (int j = 0; j < nh; ++j) spacing += std::hypot(nodes[inner[(j + 1) % nh]].x - nodes[inner[j]].x, nodes[inner[(j + 1) % nh]].y - nodes[inner[j]].y);
    spacing /= no + nh;
    for (int j = 0; j < nh; ++j) {
        double near = 1e300;
        for (int i = 0; i < no; ++i) near = std::min(near, std::hypot(nodes[outer[i]].x - nodes[inner[j]].x, nodes[outer[i]].y - nodes[inner[j]].y));
        gap += near / nh;
    }
    // As many rings as the gap holds at the loops' own spacing, so quads keep their size going out from the hole rather
    // than stretching across the whole gap; they also spread any transitions.
    const int rings = std::max(1, (int)std::lround(gap / std::max(spacing, 1e-300)));
    if (rings == 1) return ringLadder(nodes, outer, hole, quads, tris);
    std::vector<std::vector<int>> loops{inner}; // counter-clockwise, from the hole out
    for (int k = 1; k < rings; ++k) {
        const double t = (double)k / rings;
        int n = (int)std::lround(nh + (no - nh) * t);
        if ((n - nh) % 2 != 0) n += no > nh ? 1 : -1;
        n = std::max(n, 3);
        std::vector<int> loop;
        for (int j = 0; j < n; ++j) {
            const double f = (double)j / n;
            const auto a = alongLoop(nodes, inner, si, f), b = alongLoop(nodes, outer, so, f);
            loop.push_back(newNode((1 - t) * a.first + t * b.first, (1 - t) * a.second + t * b.second));
        }
        loops.push_back(loop);
    }
    loops.push_back(outer);
    std::vector<std::array<int, 4>> found;
    std::vector<std::array<int, 3>> foundTris; // an odd total leaves its one triangle in the outermost ring
    for (size_t k = 0; k + 1 < loops.size(); ++k) {
        const std::vector<int> in(loops[k].rbegin(), loops[k].rend()); // ringLadder wants the inner loop clockwise
        if (!ringLadder(nodes, loops[k + 1], in, found, k + 2 == loops.size() ? &foundTris : nullptr)) return false;
    }
    quads.insert(quads.end(), found.begin(), found.end());
    if (tris) tris->insert(tris->end(), foundTris.begin(), foundTris.end());
    return true;
}

// All-quad meshing of a region from its fixed outline: the outer loop counter-clockwise and its holes clockwise, the
// material on the left of each. The region is split by straight chords between outline points, each given inner
// points at the local spacing, until only quads are left. A chord is scored by how it leaves the outline at both ends:
// best square to it, or straight on from one side at a reflex corner, never cutting a right-angle corner; then by its
// length. So lines arriving from the next face carry straight across, holes get rows round them, and the choices
// depend on the shape's corners and counts rather than on exact positions, which keeps the topology through edits.
// The inner points' count on each chord keeps both sides even, so an even outline gives only quads; an odd one leaves
// one triangle. Inner points are then smoothed, never folding a polygon. Returns false only if no chord could be
// found anywhere, with the region's triangles from the clipper in `tris` instead.
bool quadRegion(std::vector<Node>& nodes, const std::function<int(double, double)>& newNode, const std::vector<int>& outer,
                const std::vector<std::vector<int>>& holes, std::vector<std::array<int, 4>>& quads, std::vector<std::array<int, 3>>& tris) {
    struct Region { std::vector<std::vector<int>> loops; }; // loops[0] encloses the rest
    std::vector<Region> work(1);
    work[0].loops.push_back(outer);
    for (const auto& h : holes) work[0].loops.push_back(h);
    std::set<int> fixed;
    std::map<int, double> spacing; // the length of the outline's segments near each point
    for (const auto& l : work[0].loops)
        for (size_t i = 0; i < l.size(); ++i) {
            const Node& p = nodes[l[(i + l.size() - 1) % l.size()]]; const Node& c = nodes[l[i]]; const Node& q = nodes[l[(i + 1) % l.size()]];
            const double h = 0.5 * (std::hypot(c.x - p.x, c.y - p.y) + std::hypot(q.x - c.x, q.y - c.y));
            auto it = spacing.find(l[i]);
            spacing[l[i]] = it == spacing.end() ? h : std::min(it->second, h);
            fixed.insert(l[i]);
        }
    const double deg = 180 / kPi;
    // How well an angle suits a quad corner: 90 or 180 (straight on) cost nothing, less than 90 costs most.
    auto cornerCost = [&](double a) {
        a *= deg;
        if (a < 90) return (90 - a) * 2;
        if (a <= 180) return std::min(a - 90, 180 - a) * 0.5;
        return a - 180;
    };
    bool clipped = false;
    // A loop that touches itself at a point with area on both sides is two regions joined there, as a split can leave
    // near a bridge's ends: each side is its own region, or a 4-point loop like a, x, a, y would fold into one quad. A
    // bridge's own repeats enclose no area on their inner side, so they stay.
    std::function<void(Region&&)> push = [&](Region&& r) {
        if (r.loops.size() == 1) {
            const std::vector<int>& L = r.loops[0];
            const int n = (int)L.size();
            for (int p = 0; p < n; ++p)
                for (int q = p + 2; q < n; ++q) {
                    if (L[p] != L[q] || (p == 0 && q == n - 1)) continue;
                    std::vector<int> first(L.begin() + p, L.begin() + q), second(L.begin() + q, L.end());
                    second.insert(second.end(), L.begin(), L.begin() + p);
                    if (first.size() < 3 || second.size() < 3 || cycleArea(nodes, first) <= 0 || cycleArea(nodes, second) <= 0) continue;
                    Region a, b;
                    a.loops.push_back(first);
                    b.loops.push_back(second);
                    push(std::move(a));
                    push(std::move(b));
                    return;
                }
        }
        work.push_back(std::move(r));
    };
    {
        Region start = std::move(work[0]);
        work.clear();
        push(std::move(start));
    }
    while (!work.empty()) {
        Region r = std::move(work.back());
        work.pop_back();
        if (r.loops.size() == 1 && r.loops[0].size() == 4) { quads.push_back({r.loops[0][0], r.loops[0][1], r.loops[0][2], r.loops[0][3]}); continue; }
        if (r.loops.size() == 1 && r.loops[0].size() == 3) { tris.push_back({r.loops[0][0], r.loops[0][1], r.loops[0][2]}); continue; }
        if (r.loops.size() == 1 && r.loops[0].size() < 3) continue;
        std::set<std::pair<int, int>> existing;
        for (const auto& l : r.loops) for (size_t i = 0; i < l.size(); ++i) existing.insert(std::minmax(l[i], l[(i + 1) % l.size()]));
        // Where a chord from occurrence (loop, i) toward node t would leave: the two angles it splits the corner into,
        // or false when it doesn't start into the region.
        auto leave = [&](const std::vector<int>& l, int i, int t, double& a1, double& a2) {
            const int n = (int)l.size();
            const Node& p = nodes[l[(i + n - 1) % n]]; const Node& c = nodes[l[i]]; const Node& q = nodes[l[(i + 1) % n]]; const Node& d = nodes[t];
            const double corner = turnCcw(q.x - c.x, q.y - c.y, p.x - c.x, p.y - c.y);
            a1 = turnCcw(q.x - c.x, q.y - c.y, d.x - c.x, d.y - c.y);
            a2 = corner - a1;
            return a1 > 1e-9 && a2 > 1e-9;
        };
        // Holes are joined to the outline first, by bridges walked both ways, so splitting only ever meets one loop.
        // A split must leave both parts with fewer points than the loop had, which is what makes this always end: a
        // chord's inner points could otherwise peel off one quad at a time and leave the rest as large as before.
        const bool bridging = r.loops.size() > 1;
        const int total = (int)r.loops[0].size();
        struct Cand { double cost; int la, i, lb, j, m; };
        std::vector<Cand> cands;
        for (int la = 0; la < (int)r.loops.size(); ++la)
            for (int i = 0; i < (int)r.loops[la].size(); ++i)
                for (int lb = bridging ? la + 1 : la; lb < (int)r.loops.size(); ++lb)
                    for (int j = lb == la ? i + 2 : 0; j < (int)r.loops[lb].size(); ++j) {
                        const int a = r.loops[la][i], b = r.loops[lb][j];
                        if (a == b || (la == lb && i == 0 && j == total - 1) || existing.count(std::minmax(a, b))) continue;
                        double a1, a2, b1, b2;
                        if (!leave(r.loops[la], i, b, a1, a2) || !leave(r.loops[lb], j, a, b1, b2)) continue;
                        const double len = std::hypot(nodes[a].x - nodes[b].x, nodes[a].y - nodes[b].y);
                        const double h = 0.5 * (spacing[a] + spacing[b]);
                        const double want = len / std::max(h, 1e-12) - 1;
                        int m = std::max(0, (int)std::lround(want));
                        if (!bridging) {
                            // Part a..b holds (j - i + 1) + m points, the other (total - (j - i) + 1) + m. Both even when
                            // the loop is, and both smaller than it; the count nearest the spacing that allows it.
                            const int alongA = j - i + 1, alongB = total - (j - i) + 1;
                            int best = -1;
                            for (int cand = 0; cand <= m + 1; ++cand) {
                                if (alongA + cand >= total || alongB + cand >= total) continue;
                                if (total % 2 == 0 && (alongA + cand) % 2 != 0) continue;
                                if (best < 0 || std::abs(cand - want) < std::abs(best - want)) best = cand;
                            }
                            if (best < 0) continue;
                            m = best;
                        }
                        cands.push_back({cornerCost(a1) + cornerCost(a2) + cornerCost(b1) + cornerCost(b2) + 2 * len / std::max(h, 1e-12), la, i, lb, j, m});
                    }
        std::stable_sort(cands.begin(), cands.end(), [](const Cand& x, const Cand& y) { return x.cost < y.cost; });
        const Cand* chosen = nullptr;
        for (const Cand& c : cands) {
            const int a = r.loops[c.la][c.i], b = r.loops[c.lb][c.j];
            bool clear = true;
            for (const auto& l : r.loops)
                for (size_t k = 0; k < l.size() && clear; ++k) {
                    const int e0 = l[k], e1 = l[(k + 1) % l.size()];
                    if (e0 == a || e0 == b || e1 == a || e1 == b) continue;
                    if (segCross(nodes[a], nodes[b], nodes[e0], nodes[e1])) clear = false;
                }
            if (clear) { chosen = &c; break; }
        }
        if (!chosen) {
            // No chord fits. An even loop that every point can see from its middle becomes a ring of quads round a new
            // point there, every other outline point joined to it; anything else goes to the clipper.
            const std::vector<int>& L = r.loops[0];
            const int n = (int)L.size();
            bool fan = !bridging && n % 2 == 0;
            double cx = 0, cy = 0;
            for (int v : L) { cx += nodes[v].x; cy += nodes[v].y; }
            cx /= n; cy /= n;
            for (int k = 0; k < n && fan; ++k) {
                const Node& p = nodes[L[k]]; const Node& q = nodes[L[(k + 1) % n]];
                if (cross2(p.x - cx, p.y - cy, q.x - cx, q.y - cy) <= 1e-12 * std::max(1.0, std::hypot(q.x - p.x, q.y - p.y))) fan = false;
            }
            if (fan) {
                const int mid = newNode(cx, cy);
                double hs = 0;
                for (int v : L) hs += spacing[v];
                spacing[mid] = hs / n;
                for (int k = 0; k < n; k += 2) quads.push_back({mid, L[k], L[(k + 1) % n], L[(k + 2) % n]});
                continue;
            }
            if (std::getenv("ANVIL_QDEBUG")) {
                std::printf("quadRegion clipped (%zu candidates):", cands.size());
                for (const auto& l : r.loops) { std::printf(" |"); for (int v : l) std::printf(" %d(%.6g,%.6g)", v, nodes[v].x * 1000, nodes[v].y * 1000); }
                std::printf("\n");
            }
            std::vector<int> poly = r.loops[0];
            std::vector<std::vector<int>> hs(r.loops.begin() + 1, r.loops.end());
            for (const auto& hole : hs) bridgeHole(nodes, poly, hole, hs);
            earClip(nodes, poly, tris);
            clipped = true;
            continue;
        }
        const Cand c = *chosen;
        const int a = r.loops[c.la][c.i], b = r.loops[c.lb][c.j];
        const double h = 0.5 * (spacing[a] + spacing[b]);
        std::vector<int> pts; // the chord's inner points, from a to b
        for (int k = 1; k <= c.m; ++k) {
            const double t = (double)k / (c.m + 1);
            const int id = newNode(nodes[a].x + (nodes[b].x - nodes[a].x) * t, nodes[a].y + (nodes[b].y - nodes[a].y) * t);
            spacing[id] = h;
            pts.push_back(id);
        }
        if (bridging) { // the two loops become one, the chord walked both ways
            const std::vector<int>& A = r.loops[c.la];
            const std::vector<int>& B = r.loops[c.lb];
            std::vector<int> merged;
            for (size_t k = 0; k <= A.size(); ++k) merged.push_back(A[(c.i + k) % A.size()]); // round A, back to a
            merged.insert(merged.end(), pts.begin(), pts.end());                               // over to b
            for (size_t k = 0; k <= B.size(); ++k) merged.push_back(B[(c.j + k) % B.size()]); // round B, back to b
            merged.insert(merged.end(), pts.rbegin(), pts.rend());                             // back toward a, where it starts
            Region next;
            next.loops.push_back(merged);
            for (int l = 0; l < (int)r.loops.size(); ++l) if (l != c.la && l != c.lb) next.loops.push_back(r.loops[l]);
            if (c.la != 0) std::swap(next.loops[0], next.loops[1]); // two holes joined: the outer loop stays first
            push(std::move(next));
            continue;
        }
        // A split: part A runs a..b along the loop and closes back along the chord, part B runs b..a and closes along it.
        const std::vector<int>& L = r.loops[0];
        Region ra, rb;
        ra.loops.emplace_back();
        rb.loops.emplace_back();
        for (int k = c.i; k <= c.j; ++k) ra.loops[0].push_back(L[k]);
        ra.loops[0].insert(ra.loops[0].end(), pts.rbegin(), pts.rend());
        for (int k = c.j; k != c.i; k = (k + 1) % total) rb.loops[0].push_back(L[k]);
        rb.loops[0].push_back(L[c.i]);
        rb.loops[0].insert(rb.loops[0].end(), pts.begin(), pts.end());
        push(std::move(ra));
        push(std::move(rb));
    }
    // Smoothing: each inner point moves toward the middle of its neighbours, unless that would leave a polygon round it
    // crossing itself or turned over, or make its sharpest corner sharper than it already was.
    std::map<int, std::set<int>> around;
    std::map<int, std::vector<std::pair<int, int>>> uses; // node -> (polygon, is quad)
    for (size_t q = 0; q < quads.size(); ++q)
        for (int k = 0; k < 4; ++k) { around[quads[q][k]].insert(quads[q][(k + 1) % 4]); around[quads[q][k]].insert(quads[q][(k + 3) % 4]); uses[quads[q][k]].push_back({(int)q, 1}); }
    for (size_t t = 0; t < tris.size(); ++t)
        for (int k = 0; k < 3; ++k) { around[tris[t][k]].insert(tris[t][(k + 1) % 3]); around[tris[t][k]].insert(tris[t][(k + 2) % 3]); uses[tris[t][k]].push_back({(int)t, 0}); }
    auto area3 = [&](int a, int b, int c) { return cross2(nodes[b].x - nodes[a].x, nodes[b].y - nodes[a].y, nodes[c].x - nodes[a].x, nodes[c].y - nodes[a].y); };
    auto simple = [&](int node) { // every polygon round the node is one piece, turned the right way
        for (const auto& [idx, isQuad] : uses[node]) {
            if (!isQuad) { if (area3(tris[idx][0], tris[idx][1], tris[idx][2]) <= 0) return false; continue; }
            const auto& q = quads[idx];
            const bool first = area3(q[0], q[1], q[2]) > 0 && area3(q[0], q[2], q[3]) > 0;
            const bool second = area3(q[1], q[2], q[3]) > 0 && area3(q[1], q[3], q[0]) > 0;
            if (!first && !second) return false;
        }
        return true;
    };
    auto worstCorner = [&](int node) { // the smallest corner turn of the polygons round a node, negative at a reflex corner
        double worst = 1e300;
        for (const auto& [idx, isQuad] : uses[node]) {
            const int* v = isQuad ? quads[idx].data() : tris[idx].data();
            const int n = isQuad ? 4 : 3;
            for (int k = 0; k < n; ++k) {
                const Node& p = nodes[v[(k + n - 1) % n]]; const Node& c = nodes[v[k]]; const Node& q = nodes[v[(k + 1) % n]];
                const double lp = std::hypot(c.x - p.x, c.y - p.y), lq = std::hypot(q.x - c.x, q.y - c.y);
                worst = std::min(worst, cross2(c.x - p.x, c.y - p.y, q.x - c.x, q.y - c.y) / std::max(lp * lq, 1e-300));
            }
        }
        return worst;
    };
    std::vector<int> inner;
    for (const auto& [node, nb] : around) if (!fixed.count(node)) inner.push_back(node);
    std::vector<std::pair<double, double>> placed;
    for (int node : inner) placed.push_back({nodes[node].x, nodes[node].y});
    for (int iter = 0; iter < 40; ++iter)
        for (int node : inner) {
            double x = 0, y = 0;
            for (int o : around[node]) { x += nodes[o].x; y += nodes[o].y; }
            x /= around[node].size(); y /= around[node].size();
            const double before = worstCorner(node), ox = nodes[node].x, oy = nodes[node].y;
            nodes[node].x = x; nodes[node].y = y;
            const double after = worstCorner(node);
            if (!simple(node) || after < std::min(before, 0.0) || (before > 0 && after <= 0)) { nodes[node].x = ox; nodes[node].y = oy; }
        }
    // The polygons must cover the region exactly: each outline segment used once, the same way round, every inner edge
    // twice, once each way, and their areas adding up to the region's, or some lie over others. If smoothing broke
    // that, the points go back to where the chords put them; if that fails too, it's reported and the caller meshes
    // the face as before, since anything else would open the mesh.
    auto covers = [&] {
        std::map<std::pair<int, int>, int> used;
        auto add = [&](const int* v, int n) { for (int k = 0; k < n; ++k) used[{v[k], v[(k + 1) % n]}]++; };
        for (const auto& q : quads) add(q.data(), 4);
        for (const auto& t : tris) add(t.data(), 3);
        std::set<std::pair<int, int>> outline;
        for (size_t i = 0; i < outer.size(); ++i) outline.insert({outer[i], outer[(i + 1) % outer.size()]});
        for (const auto& l : holes) for (size_t i = 0; i < l.size(); ++i) outline.insert({l[i], l[(i + 1) % l.size()]});
        double sum = 0, region = cycleArea(nodes, outer);
        for (const auto& h : holes) region += cycleArea(nodes, h);
        for (size_t q = 0; q < quads.size(); ++q) {
            const auto& v = quads[q];
            if (!(area3(v[0], v[1], v[2]) > 0 && area3(v[0], v[2], v[3]) > 0) && !(area3(v[1], v[2], v[3]) > 0 && area3(v[1], v[3], v[0]) > 0)) return false;
            sum += cycleArea(nodes, std::vector<int>(v.begin(), v.end()));
        }
        for (const auto& t : tris) { const double a = area3(t[0], t[1], t[2]); if (a <= 0) return false; sum += 0.5 * a; }
        if (std::abs(sum - region) > 1e-9 * std::max(std::abs(region), 1e-300)) return false;
        for (const auto& e : outline) if (used.count(e) != 1 || used[e] != 1 || used.count({e.second, e.first})) return false;
        for (const auto& [e, n] : used) {
            if (outline.count(e)) continue;
            auto back = used.find({e.second, e.first});
            if (n != 1 || back == used.end() || back->second != 1) return false;
        }
        return true;
    };
    if (!covers()) {
        for (size_t k = 0; k < inner.size(); ++k) { nodes[inner[k]].x = placed[k].first; nodes[inner[k]].y = placed[k].second; }
        if (!covers()) {
            if (std::getenv("ANVIL_QDEBUG")) {
                std::printf("quadRegion cover failed: outer");
                for (int v : outer) std::printf(" %d(%.9g,%.9g)", v, nodes[v].x, nodes[v].y);
                for (const auto& hl : holes) { std::printf(" | hole"); for (int v : hl) std::printf(" %d(%.9g,%.9g)", v, nodes[v].x, nodes[v].y); }
                std::printf("\n");
            }
            quads.clear();
            tris.clear();
            return false;
        }
    }
    return !clipped;
}

// A region with several holes: a cell each (holeCells), each a ring of its own (ringLadder, else chords). The cuts
// between cells get as many points as the two holes send rays to them on average (cellRays), one more or fewer where a
// cell's count would be odd, fixed along a spanning tree of the cells from its leaves in. Appends to quads and tris
// only if the cells fill the region exactly, and says whether they did.
bool holeCellRings(std::vector<Node>& nodes, const std::function<int(double, double)>& newNode, const std::vector<int>& outer,
                   const std::vector<std::vector<int>>& holes, std::vector<std::array<int, 4>>& quadsOut, std::vector<std::array<int, 3>>& trisOut) {
    std::vector<std::pair<double, double>> outerPts;
    for (int v : outer) outerPts.push_back({nodes[v].x, nodes[v].y});
    std::vector<std::vector<std::pair<double, double>>> holePts(holes.size());
    for (size_t h = 0; h < holes.size(); ++h) for (int v : holes[h]) holePts[h].push_back({nodes[v].x, nodes[v].y});
    std::vector<HoleCell> cells;
    if (!holeCells(outerPts, holePts, cells)) { if (std::getenv("ANVIL_QDEBUG")) std::printf("holeCellRings: no cells for %zu holes\n", holes.size()); return false; }
    const int np = (int)outer.size();
    std::vector<std::vector<int>> cornerNode(cells.size());
    for (size_t c = 0; c < cells.size(); ++c)
        for (const CellCorner& k : cells[c].corners)
            cornerNode[c].push_back(k.seg >= 0 ? (k.w <= 0.5 ? outer[k.seg] : outer[(k.seg + 1) % np]) : newNode(k.x, k.y));
    struct Cut { std::vector<int> cells; double rays = 0; int m = 0; std::vector<int> pts; };
    std::map<std::pair<int, int>, Cut> cuts;
    for (size_t c = 0; c < cells.size(); ++c) {
        const int nc = (int)cells[c].corners.size();
        std::vector<CellRay> rays;
        const bool rayed = cellRays(holePts[c], cells[c], rays);
        for (int k = 0; k < nc; ++k) {
            if (cells[c].cut[k] < 0) continue;
            const int a = cornerNode[c][k], b = cornerNode[c][(k + 1) % nc];
            if (a == b) continue;
            Cut& cut = cuts[std::minmax(a, b)];
            cut.cells.push_back((int)c);
            double count = 0;
            if (rayed) {
                for (const CellRay& r : rays) if (r.side == k && r.corner < 0) ++count;
            } else { // no clean rays: as many points as the hole's own spacing gives
                double around = 0;
                const auto& hp = holePts[c];
                for (size_t i = 0; i < hp.size(); ++i) around += std::hypot(hp[(i + 1) % hp.size()].first - hp[i].first, hp[(i + 1) % hp.size()].second - hp[i].second);
                count = std::max(0.0, std::hypot(nodes[a].x - nodes[b].x, nodes[a].y - nodes[b].y) / (around / hp.size()) - 1);
            }
            cut.rays += count;
        }
    }
    for (auto& [key, cut] : cuts) cut.m = (int)std::lround(cut.rays / std::max<size_t>(1, cut.cells.size()));
    auto cellCount = [&](size_t c) { // a cell's outline count: its points (corners and cuts' points) and its hole's
        int total = (int)holes[c].size();
        std::set<int> seen;
        const int nc = (int)cells[c].corners.size();
        for (int k = 0; k < nc; ++k) {
            if (k == 0 || cornerNode[c][k] != cornerNode[c][k - 1]) if (seen.insert(cornerNode[c][k]).second) ++total;
            if (cells[c].cut[k] < 0) continue;
            auto it = cuts.find(std::minmax(cornerNode[c][k], cornerNode[c][(k + 1) % nc]));
            if (it != cuts.end()) total += it->second.m;
        }
        return total;
    };
    std::vector<int> parentCell(cells.size(), -2), order;
    std::vector<std::pair<int, int>> parentCut(cells.size());
    parentCell[0] = -1;
    order.push_back(0);
    for (size_t at = 0; at < order.size(); ++at)
        for (auto& [key, cut] : cuts)
            if (cut.cells.size() == 2 && (cut.cells[0] == order[at] || cut.cells[1] == order[at])) {
                const int other = cut.cells[0] == order[at] ? cut.cells[1] : cut.cells[0];
                if (parentCell[other] != -2) continue;
                parentCell[other] = order[at];
                parentCut[other] = key;
                order.push_back(other);
            }
    for (size_t at = order.size(); at-- > 1;) {
        const int c = order[at];
        if (cellCount(c) % 2 == 0) continue;
        Cut& cut = cuts[parentCut[c]];
        cut.m += cut.m > 0 && cut.m >= cut.rays / 2 ? -1 : 1;
    }
    for (auto& [key, cut] : cuts) {
        const double ax = nodes[key.first].x, ay = nodes[key.first].y, bx = nodes[key.second].x, by = nodes[key.second].y;
        for (int k = 1; k <= cut.m; ++k) { const double t = (double)k / (cut.m + 1); cut.pts.push_back(newNode(ax + t * (bx - ax), ay + t * (by - ay))); }
    }
    if (order.size() != cells.size()) { if (std::getenv("ANVIL_QDEBUG")) std::printf("holeCellRings: cells not joined\n"); return false; }
    std::vector<std::array<int, 4>> quads;
    std::vector<std::array<int, 3>> tris;
    for (size_t c = 0; c < cells.size(); ++c) {
        std::vector<int> loop;
        const int nc = (int)cells[c].corners.size();
        for (int k = 0; k < nc; ++k) {
            const int a = cornerNode[c][k], b = cornerNode[c][(k + 1) % nc];
            if (loop.empty() || loop.back() != a) loop.push_back(a);
            if (cells[c].cut[k] < 0 || a == b) continue;
            const Cut& cut = cuts[std::minmax(a, b)];
            if (a < b) loop.insert(loop.end(), cut.pts.begin(), cut.pts.end());
            else loop.insert(loop.end(), cut.pts.rbegin(), cut.pts.rend());
        }
        while (loop.size() > 1 && loop.back() == loop.front()) loop.pop_back();
        if (loop.size() < 3) return false;
        if (!ringRows(nodes, newNode, loop, holes[c], quads, &tris) && !ringLadder(nodes, loop, holes[c], quads, &tris)) {
            std::vector<std::array<int, 4>> q;
            std::vector<std::array<int, 3>> t;
            if (!quadRegion(nodes, newNode, loop, {holes[c]}, q, t) && t.empty()) return false;
            quads.insert(quads.end(), q.begin(), q.end());
            tris.insert(tris.end(), t.begin(), t.end());
        }
    }
    double sum = 0, area = cycleArea(nodes, outer);
    for (const auto& h : holes) area += cycleArea(nodes, h);
    for (const auto& q : quads) sum += cycleArea(nodes, std::vector<int>(q.begin(), q.end()));
    for (const auto& t : tris) sum += cycleArea(nodes, std::vector<int>(t.begin(), t.end()));
    if (std::abs(sum - area) > 1e-9 * std::max(std::abs(area), 1e-300)) return false;
    quadsOut.insert(quadsOut.end(), quads.begin(), quads.end());
    trisOut.insert(trisOut.end(), tris.begin(), tris.end());
    return true;
}

struct Builder {
    const Part& part;
    const Build& build;
    GameMesh m;
    TopTools_IndexedDataMapOfShapeListOfShape e2f;
    std::vector<Grid> grids;
    std::vector<EdgeData> edges;
    std::map<int, std::set<double>> refine; // extra points on curved edges whose chords crossed something
    bool refineRequested = false;
    // Points carried onto straight edges between flat faces, so lines continue across them (spreadLines).
    std::map<int, std::set<double>> spread;
    struct PlaneLoop {
        std::vector<double> x, y;  // points in the face's plane, in order, the material on the left
        std::vector<int> edge;     // per segment (from point i to i + 1): its edge
        std::vector<double> t0, t1; // and that edge's parameters at its ends
        std::vector<char> vertex;  // per point: where two edges meet
    };
    // The simple mode (the user's reference, Docs/Design.md "Simple topology"): lines only where the shape makes them,
    // n-gons where it doesn't. Off, the older all-quad machinery (rings, cells, chords, boxes) meshes faces instead.
    bool simple = true;
    std::map<std::pair<int, long long>, gp_Dir> lineDir; // (edge, parameter key) -> the direction of a flat face's line ending there
    static long long tKey(double t) { return std::llround(t * 1e9); }
    bool incomingDir(int fi, int e, double t, const gp_Pln& pln, double& dx, double& dy) const;
    // A line in a flat face, from a loop's point (or, for a symmetry line, a spot on segment fromSegment of that loop where
    // a point is still to be added) to where it meets a loop. mirror: the symmetry it lies on, or -1.
    struct FaceRay { int fromLoop, fromPoint, toLoop, toSegment; double w, dx, dy; int fromSegment = -1; double fromW = 0; int mirror = -1; };
    // Symmetry (findMirrors): a plane a flat face with one round hole is mirror-symmetric about, through the hole's centre.
    struct Mirror { gp_Pnt c; gp_Dir m; int source; };
    std::vector<Mirror> mirrors;
    std::map<int, std::vector<int>> mirrorsOf;          // flat face -> the mirrors it is symmetric about (lines carry on across it)
    std::vector<std::pair<gp_Pnt, int>> mirrorPoints;   // points where a symmetry line reached an edge, and its mirror
    int mirrorAtPoint(const gp_Pnt& p) const { for (const auto& [q, k] : mirrorPoints) if (q.Distance(p) < 1e-9) return k; return -1; }
    struct MirrorRay { double x, y, dx, dy; int mirror; }; // in a face's plane: from the hole's centre, along a symmetry
    std::vector<MirrorRay> mirrorRaysIn(int fi, const gp_Pln& pln, double su, double sv) const;
    int mirrorArriving(int fi, const gp_Pln& pln, const gp_Pnt& p, double su, double sv, double& dx, double& dy) const;
    // Edge loops round an extrusion (levelRows): the levels of its round side walls' rows, which its flat side walls cross.
    std::map<int, std::vector<std::pair<gp_Pnt, gp_Dir>>> levelOf; // flat side wall -> levels (a point, the extrusion's way)
    bool levelRows();
    bool levelArriving(int fi, const gp_Pln& pln, const gp_Pnt& p, double su, double sv, double& dx, double& dy) const;
    void findMirrors();
    bool symmetricAbout(int fi, const gp_Pnt& c, const gp_Dir& m) const;
    std::vector<FaceRay> faceRays(const std::vector<std::vector<std::pair<double, double>>>& pts, const std::vector<std::vector<char>>& corner,
                                  const std::vector<std::vector<std::array<double, 2>>>& incoming, const std::vector<std::vector<int>>* incomingMirror = nullptr,
                                  const std::vector<MirrorRay>* cutRays = nullptr) const;
    bool featureLines();
    void holeRows();
    void setupHoleBoxes();
    struct BoxRef { int face, box; std::vector<int> edges; };
    std::vector<BoxRef> boxRefs; // every box, with its hole's edges (setupHoleBoxes)
    bool fitBoxRows();
    double rowAt(int f, int e, double t) const; // the wall row through edge e's point t, NaN unless e runs along f's rows' way
    bool putPoint(int e, double t);
    // Straight edges between two flat faces hold a count of segments, its points always evenly spaced along the edge.
    std::map<int, int> evenCount;
    bool evenEdge(int e) const;
    int segmentsOf(int e) const;
    bool raiseCount(int e, int n);
    std::vector<PlaneLoop> planeLoops(int fi) const;
    bool freeEdge(int e) const;
    bool spreadLines();
    bool evenFlatFaces();
    // A blend that goes all the way round a round wall, meshed as one ring of equal quads (setupRings, meshRing).
    struct RingColumn { int piece = -1; double at = 0, vWall = 0, vOther = 0, angle = 0; gp_Pnt wallPoint, otherPoint; }; // angle: the wall's u
    struct Ring { std::vector<int> pieces; int wall = -1, axis = 0, rows = 1; std::vector<RingColumn> columns; std::vector<int> otherRim; };
    std::vector<Ring> rings;
    std::vector<int> ringOf;                       // per face: its ring, or -1
    std::map<int, std::vector<double>> ringEdgeTs; // a ring's rim edge -> the only parameters it's divided at
    struct MovedCorner { TopoDS_Vertex corner; gp_Pnt to; int wall; }; // wall: the face whose column it's on, or -1
    std::vector<MovedCorner> movedCorners;
    const MovedCorner* movedCornerAt(const gp_Pnt& p) const { for (const MovedCorner& m : movedCorners) if (m.to.Distance(p) < 1e-12) return &m; return nullptr; }
    void setupRings();
    bool meshRing(const Ring& ring, GameMesh& piece);

    TopTools_DataMapOfShapeInteger faceAt; // each face's place in build.faces
    int faceIndex(const TopoDS_Shape& s) const { const int* i = faceAt.Seek(s); return i ? *i : -1; }
    void mapShape() {
        TopExp::MapShapesAndAncestors(build.shape, TopAbs_EDGE, TopAbs_FACE, e2f);
        for (size_t i = 0; i < build.faces.size(); ++i) if (!faceAt.IsBound(build.faces[i].face)) faceAt.Bind(build.faces[i].face, (int)i);
    }

    // Whether the edges between `wall` and the faces of blend `feature` close into a loop: the blend goes all round it,
    // however many pieces the kernel cut it into. goesRound: and the wall is a whole turn of a cylinder or cone.
    std::map<std::pair<int, const Feature*>, bool> closedRims;
    bool rimClosed(int wall, const Feature* feature);
    bool goesRound(int wall, const Feature* feature);
    void setupGrids();
    void resolveCoaxial();
    void computeLines();
    void alignBlends();
    void applySegments();
    // Corners an edge shorter than the mesh's precision joins, each with the one that stands for them all.
    std::vector<std::pair<TopoDS_Vertex, TopoDS_Vertex>> joinedCorners;
    TopoDS_Vertex standIn(const TopoDS_Vertex& v) const;
    gp_Pnt cornerPoint(const TopoDS_Vertex& v) const;
    void joinTinyEdges();
    bool staysAtItsEnd(const TopoDS_Edge& edge) const;
    void discretizeEdges();
    bool curveNeedsMidpoint(const EdgeData& d) const;
    std::map<int, bool> needsMidpoint; // its answers by edge, which rest on the shape and the side counts: the same every round
    bool meshFace(int fi, GameMesh& out, std::vector<std::pair<int, double>>& wants);
    void removePockets();
    void buildQuads();
    void orientIslands();
    std::set<const EdgeData*> joinRings();
    void relaxCurved();
    void applyHinges();
    bool tangentEdge(const EdgeData& d) const;
    void pack();
    void faceStats();
    bool unwrapLayout();
    void run();
};

bool Builder::rimClosed(int wall, const Feature* feature) {
    auto known = closedRims.find({wall, feature});
    if (known != closedRims.end()) return known->second;
    TopTools_IndexedMapOfShape corners;
    std::vector<int> uses;
    bool any = false;
    for (int e = 1; e <= e2f.Extent(); ++e) {
        bool onWall = false, onBlend = false;
        for (TopTools_ListOfShape::Iterator it(e2f(e)); it.More(); it.Next()) {
            const int f = faceIndex(it.Value());
            if (f == wall) onWall = true;
            else if (f >= 0 && grids[f].feature == feature) onBlend = true;
        }
        const TopoDS_Edge edge = TopoDS::Edge(e2f.FindKey(e));
        if (!onWall || !onBlend || BRep_Tool::Degenerated(edge)) continue;
        any = true;
        TopoDS_Vertex a, z;
        TopExp::Vertices(edge, a, z);
        for (const TopoDS_Vertex& v : {a, z}) {
            const int i = corners.Add(v);
            if (i > (int)uses.size()) uses.resize(i, 0);
            ++uses[i - 1];
        }
    }
    bool closed = any;
    for (int u : uses) if (u != 2) closed = false;
    closedRims[{wall, feature}] = closed;
    return closed;
}

bool Builder::goesRound(int wall, const Feature* feature) {
    if (!feature || (grids[wall].type != Surf::Cylinder && grids[wall].type != Surf::Cone)) return false;
    double u0, u1, v0, v1;
    BRepTools::UVBounds(build.faces[wall].face, u0, u1, v0, v1);
    return u1 - u0 > 2 * kPi - 1e-6 && rimClosed(wall, feature);
}

void Builder::setupGrids() {
    closedRims.clear();
    grids.resize(build.faces.size());
    for (size_t i = 0; i < build.faces.size(); ++i) {
        Grid& g = grids[i];
        const FaceRec& r = build.faces[i];
        g.feature = findFeature(part, r.feature);
        BRepAdaptor_Surface a(r.face, true);
        g.sides = g.feature ? std::max(3, g.feature->sides) : 24;
        g.sidesExplicit = g.feature && g.feature->sidesExplicit;
        // Blends and swept faces divide their own angle range, since it rarely matches a world grid. A full turn from a
        // sketch, like an extruded circle or a revolved profile, follows the grid instead, so walls sharing a circle
        // can share its columns: those are the round shapes, now that there are no primitives.
        const bool blend = g.feature && (g.feature->kind == Kind::Fillet || g.feature->kind == Kind::Chamfer);
        const bool sketchMade = g.feature && (g.feature->kind == Kind::Extrude || g.feature->kind == Kind::Revolve || g.feature->kind == Kind::Sweep || g.feature->kind == Kind::Loft);
        double fu0 = 0, fu1 = 0, fv0 = 0, fv1 = 0;
        BRepTools::UVBounds(r.face, fu0, fu1, fv0, fv1);
        const bool fullTurn = fu1 - fu0 > 2 * kPi - 1e-6;
        // Every face of a revolve turns about its axis, so all of them take the revolve's columns at its fixed angles,
        // whole or cut short by other features: a side count per 360 degrees means one angular grid for the whole
        // feature. Only an extrude's arcs, each round its own centre, divide their own range.
        const bool revolveMade = g.feature && g.feature->kind == Kind::Revolve;
        bool fillet = blend || (sketchMade && !fullTurn && !revolveMade);
        switch (a.GetType()) {
        case GeomAbs_Plane:
            g.type = Surf::Plane;
            g.sides = 0;
            break;
        case GeomAbs_Cylinder:
            g.type = Surf::Cylinder;
            g.su = a.Cylinder().Radius();
            g.uniform = fillet;
            break;
        case GeomAbs_Cone: {
            g.type = Surf::Cone;
            gp_Cone c = a.Cone();
            double rm = c.RefRadius() + 0.5 * (fv0 + fv1) * std::sin(c.SemiAngle());
            g.su = std::max(std::abs(rm), 1e-4);
            g.uniform = fillet;
            break;
        }
        default: {
            g.type = Surf::Other;
            g.developable = false;
            g.uniform = true;
            g.useRows = true;
            const double u0 = fu0, u1 = fu1, v0 = fv0, v1 = fv1;
            auto len = [&](bool alongU) {
                double l = 0; gp_Pnt prev;
                for (int k = 0; k <= 12; ++k) {
                    double t = k / 12.0;
                    gp_Pnt p = alongU ? a.Value(u0 + t * (u1 - u0), 0.5 * (v0 + v1)) : a.Value(0.5 * (u0 + u1), v0 + t * (v1 - v0));
                    if (k) l += p.Distance(prev);
                    prev = p;
                }
                return l;
            };
            g.su = std::max(len(true) / std::max(u1 - u0, 1e-6), 1e-4);
            g.sv = std::max(len(false) / std::max(v1 - v0, 1e-6), 1e-4);
            if (a.GetType() == GeomAbs_Sphere) {
                g.sphere = true;
                g.su = g.sv = a.Sphere().Radius();
            }
            // A torus or sphere a revolve made (not a blend) takes its columns at the revolve's fixed angles, as its
            // cylinders and cones do: dividing its own angle range put a torus cut by other features off the cone
            // beside it, though both came from one revolve (the user's Tripod hub).
            g.anchored = !blend && (a.GetType() == GeomAbs_Torus || a.GetType() == GeomAbs_Sphere || (revolveMade && a.GetType() == GeomAbs_SurfaceOfRevolution));
            break;
        }
        }
    }
}

// Coaxial walls that share a circle must share one vertex ring, so one setting has to win.
void Builder::resolveCoaxial() {
    std::set<std::string> warned;
    // The faces that follow the grid round an axis, with that axis: found once, since a blend's walls are all compared.
    std::vector<std::optional<gp_Ax3>> axes(grids.size());
    for (size_t i = 0; i < grids.size(); ++i) {
        const Grid& g = grids[i];
        if (g.type == Surf::Plane || (g.uniform && !g.anchored)) continue;
        BRepAdaptor_Surface a(build.faces[i].face, true);
        if (g.type == Surf::Cylinder) axes[i] = a.Cylinder().Position();
        else if (g.type == Surf::Cone) axes[i] = a.Cone().Position();
        else if (g.anchored && a.GetType() == GeomAbs_Torus) axes[i] = a.Torus().Position();
        else if (g.anchored && a.GetType() == GeomAbs_Sphere) axes[i] = a.Sphere().Position();
    }
    auto isBlend = [&](int i) { return grids[i].feature && (grids[i].feature->kind == Kind::Fillet || grids[i].feature->kind == Kind::Chamfer); };
    auto merge = [&](int a, int b) {
            if (!axes[a] || !axes[b]) return;
            const gp_Ax3 &ax = *axes[a], &bx = *axes[b];
            // Their axes may point opposite ways: a revolved cone's often points down, where a cylinder's points up.
            gp_Ax1 a1 = ax.Axis(), b1 = bx.Axis();
            const bool flipped = a1.Direction().Dot(b1.Direction()) < 0;
            if (flipped) b1.Reverse();
            if (a1.Angle(b1) > 1e-7 || !a1.IsCoaxial(b1, 1e-7, 1e-7)) return;
            Grid& ga = grids[a]; Grid& gb = grids[b];
            bool aWins = ga.sidesExplicit != gb.sidesExplicit ? ga.sidesExplicit
                       : ga.sides != gb.sides ? ga.sides > gb.sides
                       : build.faces[a].root < build.faces[b].root;
            int w = aWins ? a : b, l = aWins ? b : a;
            Grid& gw = grids[w]; Grid& gl = grids[l];
            gp_Ax3 wx = aWins ? ax : bx, lx = aWins ? bx : ax;
            std::string key = edgeKey(build.faces[a].root, build.faces[b].root);
            if (gw.sides != gl.sides && gw.sidesExplicit && gl.sidesExplicit && warned.insert(key).second)
                m.issues.push_back({Issue::Warn, build.faces[l].root + " has " + std::to_string(gl.sides) + " sides but shares a circle with " +
                                    build.faces[w].root + " at " + std::to_string(gw.sides) + "; the higher count wins."});
            gl.sides = gw.sides;
            gl.sidesExplicit = gw.sidesExplicit;
            // Rotate the loser's columns so both walls meet at the same vertices. With opposite axes the loser's angles
            // run the other way round, so its offset is mirrored.
            if (flipped) gl.phase = wx.XDirection().AngleWithRef(lx.XDirection(), wx.Direction()) - gw.phase;
            else gl.phase = lx.XDirection().AngleWithRef(wx.XDirection(), lx.Direction()) + gw.phase;
    };
    // A blend all the way round a round wall shares that wall's rim, as two walls share a circle, and meshes as one ring
    // on the wall's columns (alignBlends, setupRings). So the same rule picks their count: one set by hand beats an
    // automatic one, and of two set by hand the higher wins, with a warning. The blend then takes the wall's columns.
    // Skipping blends given a count kept the Tripod's counterbore fillet off its hole's lines, both set to 12.
    auto shareRim = [&](int blend, int wall) {
        Grid& gb = grids[blend]; Grid& gw = grids[wall];
        if (!isBlend(blend) || !gb.sidesExplicit || isBlend(wall) || gw.sides == gb.sides || !goesRound(wall, gb.feature)) return;
        const bool blendWins = !gw.sidesExplicit || gb.sides > gw.sides;
        const std::string& blendId = gb.feature->id;
        if (gw.sidesExplicit && warned.insert(edgeKey(blendId, build.faces[wall].root)).second)
            m.issues.push_back({Issue::Warn, (blendWins ? build.faces[wall].root : blendId) + " has " + std::to_string(std::min(gb.sides, gw.sides)) +
                                " sides but " + (blendWins ? blendId + " goes round it" : "goes round " + build.faces[wall].root) +
                                " at " + std::to_string(std::max(gb.sides, gw.sides)) + "; the higher count wins."});
        if (!blendWins) return;
        gw.sides = gb.sides;
        gw.sidesExplicit = true;
    };
    for (int pass = 0; pass < 3; ++pass) {
        std::map<int, std::set<int>> besideBlend; // a blend sits where two walls used to touch, and they still have to agree
        for (int e = 1; e <= e2f.Extent(); ++e) {
            std::vector<int> fs;
            for (TopTools_ListOfShape::Iterator it(e2f(e)); it.More(); it.Next()) {
                int f = faceIndex(it.Value());
                if (f >= 0 && std::find(fs.begin(), fs.end(), f) == fs.end()) fs.push_back(f);
            }
            if (fs.size() != 2) continue;
            shareRim(fs[0], fs[1]);
            shareRim(fs[1], fs[0]);
            merge(fs[0], fs[1]);
            if (isBlend(fs[0]) && !isBlend(fs[1])) besideBlend[fs[0]].insert(fs[1]);
            if (isBlend(fs[1]) && !isBlend(fs[0])) besideBlend[fs[1]].insert(fs[0]);
        }
        for (const auto& [blend, walls] : besideBlend)
            for (int a : walls) for (int b : walls) if (a < b) merge(a, b);
    }
}

// A blend's Segments setting: how many strips run across it, from one neighbor to the other. The direction along its
// edge is decided by the shape it sits on, so this is the only other one. Flat blends have no grid to divide.
void Builder::applySegments() {
    for (size_t i = 0; i < build.faces.size(); ++i) {
        Grid& g = grids[i];
        const bool isBlend = g.feature && (g.feature->kind == Kind::Fillet || g.feature->kind == Kind::Chamfer);
        if (!isBlend || g.feature->segments < 1 || g.type == Surf::Plane) continue;
        double u0, u1, v0, v1;
        BRepTools::UVBounds(build.faces[i].face, u0, u1, v0, v1);
        BRepAdaptor_Surface a(build.faces[i].face, true);
        bool acrossU;
        if (g.aligned[0] != g.aligned[1]) acrossU = g.aligned[1];
        else if (a.GetType() == GeomAbs_Cylinder) acrossU = true;   // a fillet along a straight edge: its angle runs across
        else if (a.GetType() == GeomAbs_Cone || a.GetType() == GeomAbs_Torus) acrossU = false; // around a circle: u follows the circle
        else acrossU = (u1 - u0) * g.su < (v1 - v0) * g.sv;         // otherwise, across is the short way
        const int n = (int)std::lround(g.feature->segments);
        std::vector<double>& lines = acrossU ? g.us : g.vs;
        const double from = acrossU ? u0 : v0, to = acrossU ? u1 : v1;
        lines.clear();
        for (int k = 1; k < n; ++k) lines.push_back(from + (to - from) * k / n);
        if (!acrossU) g.useRows = true;
    }
}

// A blend takes its columns from the curved face beside it, at the exact spots that face's lines cross their shared
// edge. That works for any blend surface, side count or seam angle, and the shared edge gets one set of points, so quads
// can run from one face into the next. A blend given its own side count keeps it unless it goes all round the wall
// (see resolveCoaxial), and one that only touches part of a neighbor keeps its own division, because those lines
// wouldn't reach across the rest of it.
// Blends in a row take them in turn: a fillet beside a chamfer beside a hole follows the hole through the chamfer, once
// the chamfer has its columns. Before, a blend beside another blend kept its own division, so a fillet round a
// chamfered hole didn't line up with the hole's sides. A blend between two round walls follows one: see `Choice`.
void Builder::alignBlends() {
    struct Choice { int axis = 0; std::vector<double> lines; bool ring = false; double same = kSnap; int sides = 0; int wall = -1; };
    for (int pass = 0; pass < 8; ++pass) {
        bool grew = false;
        std::map<int, Choice> chosen; // per blend, the wall it follows this pass
        for (int e = 1; e <= e2f.Extent(); ++e) {
            std::vector<int> fs;
            for (TopTools_ListOfShape::Iterator it(e2f(e)); it.More(); it.Next()) {
                int f = faceIndex(it.Value());
                if (f >= 0 && std::find(fs.begin(), fs.end(), f) == fs.end()) fs.push_back(f);
            }
            if (fs.size() != 2) continue;
            for (int side = 0; side < 2; ++side) {
                const int blend = fs[side], wall = fs[1 - side];
                Grid& gb = grids[blend];
                const Grid& gw = grids[wall];
                const bool isBlend = gb.feature && (gb.feature->kind == Kind::Fillet || gb.feature->kind == Kind::Chamfer);
                if (!isBlend || gb.type == Surf::Plane || (gw.type != Surf::Cylinder && gw.type != Surf::Cone) || gw.us.empty()) continue;
                // A blend given its own count keeps it, unless it goes all round this wall: then resolveCoaxial already
                // made their counts one, and it follows the wall's columns.
                if (gb.sidesExplicit && !goesRound(wall, gb.feature)) continue;
                const bool wallIsBlend = gw.feature && (gw.feature->kind == Kind::Fillet || gw.feature->kind == Kind::Chamfer);
                // First a wall's own columns; then, pass by pass, those a blend took round its circle (u) from its wall.
                if (pass == 0 ? wallIsBlend : !wallIsBlend || !gw.aligned[0] || gb.aligned[0] || gb.aligned[1]) continue;
                const TopoDS_Edge edge = TopoDS::Edge(e2f.FindKey(e).Oriented(TopAbs_FORWARD));
                if (BRep_Tool::Degenerated(edge)) continue;
                TopoDS_Face fw = TopoDS::Face(build.faces[wall].face.Oriented(TopAbs_FORWARD)), fb = TopoDS::Face(build.faces[blend].face.Oriented(TopAbs_FORWARD));
                double wf, wl, bf, bl;
                Handle(Geom2d_Curve) pw = BRep_Tool::CurveOnSurface(edge, fw, wf, wl), pb = BRep_Tool::CurveOnSurface(edge, fb, bf, bl);
                if (pw.IsNull() || pb.IsNull()) continue;
                // The direction the edge runs along on the blend is the one these lines divide.
                const gp_Pnt2d start = pb->Value(bf), end = pb->Value(bl), middle = pb->Value(0.5 * (bf + bl));
                const bool alongU = std::abs(end.X() - start.X()) + std::abs(middle.X() - start.X()) >= std::abs(end.Y() - start.Y()) + std::abs(middle.Y() - start.Y());
                std::vector<double> mapped;
                const int K = 96;
                std::vector<double> wallU; // the wall's angle along the edge
                for (int k = 0; k <= K; ++k) wallU.push_back(pw->Value(wf + (wl - wf) * k / K).X());
                for (double line : gw.us) {
                    double prevT = wf, prevV = wallU[0];
                    for (int k = 1; k <= K; ++k) {
                        double t = wf + (wl - wf) * k / K, cur = wallU[k], fa = prevV - line, fb2 = cur - line;
                        if (std::abs(fa) > 1e-12 && fa * fb2 < 0) {
                            double a = prevT, b = t;
                            for (int it = 0; it < 48; ++it) {
                                double mid = 0.5 * (a + b), fm = pw->Value(mid).X() - line;
                                if (fa * fm <= 0) b = mid; else { a = mid; fa = fm; }
                            }
                            const gp_Pnt2d p = pb->Value(0.5 * (a + b));
                            mapped.push_back(alongU ? p.X() : p.Y());
                        } else if (std::abs(fb2) < 1e-12 && k < K) {
                            const gp_Pnt2d p = pb->Value(t);
                            mapped.push_back(alongU ? p.X() : p.Y());
                        }
                        prevT = t; prevV = cur;
                    }
                }
                double u0, u1, v0, v1;
                BRepTools::UVBounds(build.faces[blend].face, u0, u1, v0, v1);
                const double lo = alongU ? u0 : v0, hi = alongU ? u1 : v1;
                std::vector<double> inside;
                for (double m : mapped) if (m > lo + 1e-7 && m < hi - 1e-7) inside.push_back(m);
                if (inside.size() < 2) continue; // even 3 sides crosses twice; one line is a small piece of something else
                std::sort(inside.begin(), inside.end());
                inside.erase(std::unique(inside.begin(), inside.end(), [](double a, double b) { return std::abs(a - b) < 1e-7; }), inside.end());
                // How much of the blend this edge runs along. It's measured on the edge and not from the lines, because a
                // low side count has few lines, which would look like a partial edge.
                double covered0 = 1e300, covered1 = -1e300;
                for (int k = 0; k <= 32; ++k) {
                    const gp_Pnt2d p = pb->Value(bf + (bl - bf) * k / 32.0);
                    const double value = alongU ? p.X() : p.Y();
                    covered0 = std::min(covered0, value);
                    covered1 = std::max(covered1, value);
                }
                if (covered1 - covered0 < 0.7 * (hi - lo)) continue;
                const int axis = alongU ? 0 : 1;
                double spacing = std::min(inside.front() - lo, hi - inside.back());
                for (size_t i = 0; i + 1 < inside.size(); ++i) spacing = std::min(spacing, inside[i + 1] - inside[i]);
                // Exact surfaces agree on both rims. Only a freeform blend's rims differ slightly, so only it gets the wider
                // tolerance: a second rim on the same columns adds nothing there, and rim points snap onto the columns.
                BRepAdaptor_Surface surface(build.faces[blend].face, true);
                const GeomAbs_SurfaceType kind = surface.GetType();
                const bool approximate = kind != GeomAbs_Cylinder && kind != GeomAbs_Cone && kind != GeomAbs_Torus && kind != GeomAbs_Sphere;
                // Every blend takes the wall's columns: each line across starts where a wall line meets their shared edge,
                // whatever the blend's shape. A freeform fillet round a hole that runs into a side face kept its own
                // division before, so it didn't line up with the hole's sides (F9 problem-180352).
                // Only a whole ring also gets the wider tolerance below, which merges both rims' columns and snaps rim
                // points onto them: it needs a ring round the wall with evenly spaced lines, and walls on every side,
                // since another surface's rim has its own dense points, which the wider tolerance would collapse.
                bool ring = approximate;
                if (ring) {
                    TopoDS_Vertex first, last;
                    TopExp::Vertices(edge, first, last);
                    ring = first.IsSame(last) && covered1 - covered0 >= 0.98 * (hi - lo);
                }
                if (ring) {
                    double around0 = 1e300, around1 = -1e300;
                    for (int k = 0; k <= 32; ++k) {
                        const double value = pw->Value(wf + (wl - wf) * k / 32.0).X();
                        around0 = std::min(around0, value);
                        around1 = std::max(around1, value);
                    }
                    ring = around1 - around0 >= 0.98 * 2 * kPi;
                }
                for (int other = 1; other <= e2f.Extent() && ring; ++other) {
                    std::vector<int> around;
                    for (TopTools_ListOfShape::Iterator it(e2f(other)); it.More(); it.Next()) {
                        int f = faceIndex(it.Value());
                        if (f >= 0 && std::find(around.begin(), around.end(), f) == around.end()) around.push_back(f);
                    }
                    if (around.size() != 2 || (around[0] != blend && around[1] != blend)) continue;
                    const Grid& next = grids[around[0] == blend ? around[1] : around[0]];
                    if (next.type != Surf::Cylinder && next.type != Surf::Cone) ring = false;
                }
                if (ring) {
                    double smallest = hi - lo, largest = 0;
                    for (size_t i = 0; i + 1 < inside.size(); ++i) { smallest = std::min(smallest, inside[i + 1] - inside[i]); largest = std::max(largest, inside[i + 1] - inside[i]); }
                    ring = !(largest > 1.3 * smallest || inside.front() - lo > 1.3 * largest || hi - inside.back() > 1.3 * largest);
                }
                // A blend follows one wall: the one it goes round, whose angle its edge spans most, so the most lines.
                // Taking every round wall's lines mixed a hole's sides with the few lines of a curved side face the
                // fillet also touches, which broke the hole's fixed spacing (F9 problem-181401).
                // Simple mode: a fillet or chamfer keeps its own even division, its perfect shape, unless it goes all
                // round the wall, where the wall's columns are just as even; the faces beside it take n-gons instead.
                // All round means its pieces together: a fillet round a hole in the Tripod's round leg end came in
                // pieces, kept its own 17 sides against the hole's 24, and met the hole's lines nowhere.
                if (simple && !rimClosed(wall, gb.feature)) continue;
                Choice& c = chosen[blend];
                if (inside.size() > c.lines.size()) c = {axis, inside, ring, ring ? spacing * 0.25 : kSnap, gw.sides, wall};
            }
        }
        for (auto& [blend, c] : chosen) {
            Grid& gb = grids[blend];
            std::vector<double>& target = c.axis == 0 ? gb.us : gb.vs;
            if (!gb.aligned[c.axis]) { target.clear(); grew = true; }
            gb.aligned[c.axis] = true;
            for (double value : c.lines) {
                bool known = false;
                for (double t : target) if (std::abs(t - value) < c.same) known = true;
                if (!known) target.push_back(value);
            }
            std::sort(target.begin(), target.end());
            if (c.ring) { gb.snap[c.axis] = c.same; gb.approximate = true; }
            gb.sides = c.sides;
            gb.follows = c.wall;
        }
        if (!grew) break;
    }
}

// Whether every edge of flat face fi has a mirror image among its edges in the plane through c with normal m: both ends
// reflected onto an edge's ends, and the reflected middle on it (compared directly for an open line or arc, whose
// parameter middle is its true middle; projected onto the curve otherwise).
bool Builder::symmetricAbout(int fi, const gp_Pnt& c, const gp_Dir& m) const {
    struct E { gp_Pnt a, b, mid; TopoDS_Edge e; bool exact; };
    std::vector<E> es;
    const TopoDS_Face ff = TopoDS::Face(build.faces[fi].face.Oriented(TopAbs_FORWARD));
    double lo[3] = {1e300, 1e300, 1e300}, hi[3] = {-1e300, -1e300, -1e300};
    for (TopExp_Explorer ex(ff, TopAbs_EDGE); ex.More(); ex.Next()) {
        const TopoDS_Edge e = TopoDS::Edge(ex.Current());
        if (BRep_Tool::Degenerated(e)) continue;
        bool seen = false;
        for (const E& x : es) if (x.e.IsSame(e)) seen = true;
        if (seen) continue;
        BRepAdaptor_Curve cv(e);
        const double f = cv.FirstParameter(), l = cv.LastParameter();
        E x{cv.Value(f), cv.Value(l), cv.Value(0.5 * (f + l)), e, false};
        x.exact = (cv.GetType() == GeomAbs_Line || cv.GetType() == GeomAbs_Circle) && x.a.Distance(x.b) > 1e-9;
        for (const gp_Pnt& p : {x.a, x.b, x.mid}) for (int k = 0; k < 3; ++k) { lo[k] = std::min(lo[k], p.Coord(k + 1)); hi[k] = std::max(hi[k], p.Coord(k + 1)); }
        es.push_back(x);
    }
    if (es.empty()) return false;
    // Within a millionth of the face's size, or the precision the kernel gives the two edges, whichever is more: an
    // intersection curve (a slot's end wall meeting a revolved top) is only an approximation, good to its tolerance.
    const double base = 1e-7 + 1e-6 * std::sqrt((hi[0] - lo[0]) * (hi[0] - lo[0]) + (hi[1] - lo[1]) * (hi[1] - lo[1]) + (hi[2] - lo[2]) * (hi[2] - lo[2]));
    auto reflect = [&](const gp_Pnt& p) { return p.Translated(gp_Vec(m) * (-2 * gp_Vec(c, p).Dot(gp_Vec(m)))); };
    const bool debug = std::getenv("ANVIL_MIRRORS") && build.faces[fi].id == std::getenv("ANVIL_MIRRORS");
    for (const E& x : es) {
        const gp_Pnt a = reflect(x.a), b = reflect(x.b), mid = reflect(x.mid);
        bool matched = false;
        // A closed edge (a whole circle) has one point where it starts and ends, a seam that needn't be symmetric: it is
        // matched by its curve alone, its reflected start and middle both on a closed edge.
        const bool closed = x.a.Distance(x.b) < base;
        for (const E& y : es) {
            const double tol = base + 2 * std::max(BRep_Tool::Tolerance(x.e), BRep_Tool::Tolerance(y.e));
            if (closed) {
                if (y.a.Distance(y.b) >= base) continue;
                double f, l;
                Handle(Geom_Curve) cu = BRep_Tool::Curve(y.e, f, l);
                if (cu.IsNull()) continue;
                GeomAPI_ProjectPointOnCurve p1(a, cu, f, l), p2(mid, cu, f, l);
                if (p1.NbPoints() > 0 && p1.LowerDistance() < tol && p2.NbPoints() > 0 && p2.LowerDistance() < tol) { matched = true; break; }
                continue;
            }
            if (!((a.Distance(y.a) < tol && b.Distance(y.b) < tol) || (a.Distance(y.b) < tol && b.Distance(y.a) < tol))) continue;
            if (x.exact && y.exact) { if (mid.Distance(y.mid) < tol) { matched = true; break; } continue; }
            double f, l;
            Handle(Geom_Curve) cu = BRep_Tool::Curve(y.e, f, l);
            if (cu.IsNull()) continue;
            GeomAPI_ProjectPointOnCurve pr(mid, cu, f, l);
            if (pr.NbPoints() > 0 && pr.LowerDistance() < tol) { matched = true; break; }
        }
        if (!matched) {
            if (debug) {
                double best = 1e300;
                for (const E& y : es) best = std::min(best, std::min(a.Distance(y.a) + b.Distance(y.b), a.Distance(y.b) + b.Distance(y.a)));
                std::printf("  normal (%.4f %.4f %.4f): edge (%.5f %.5f %.5f)-(%.5f %.5f %.5f) has no image, nearest ends off by %.3g, base %.3g\n", m.X(), m.Y(), m.Z(),
                            x.a.X(), x.a.Y(), x.a.Z(), x.b.X(), x.b.Y(), x.b.Z(), best, base);
            }
            return false;
        }
    }
    return true;
}

// Symmetry lines (the user's second Tripod reference). A flat face with one round hole that needs a cut (faceRays) is cut
// along its own mirror axes through the hole's centre: the Tripod's bottom into six, along its three legs and the three
// gaps between them, where one straight cut used to leave two n-gons of 31 and 34 sides. A mirror is a plane through the
// hole's centre, square to the face, about which every edge of the face has its image (symmetricAbout); the candidates
// are the planes through the centre and each outline edge's ends and middle. A ring between circles round one centre is
// left to the ring rule (faceRays), every line through its centre being a mirror.
// A symmetry line carries on across each flat face symmetric about the same plane (mirrorsOf), as the Tripod's leg line
// runs up its slot's end wall; and an arc beside the face that divides its own range and is cut in two by the plane gets
// an even count (Grid.evenCols), so a column lies on the line, as on the wall between two legs.
void Builder::findMirrors() {
    mirrors.clear(); mirrorsOf.clear(); mirrorPoints.clear();
    if (!simple) return;
    auto circleCentre = [&](const TopoDS_Wire& w, gp_Pnt& c, double& r) {
        bool any = false;
        for (TopExp_Explorer ex(w, TopAbs_EDGE); ex.More(); ex.Next()) {
            const TopoDS_Edge e = TopoDS::Edge(ex.Current());
            if (BRep_Tool::Degenerated(e)) continue;
            BRepAdaptor_Curve cv(e);
            if (cv.GetType() != GeomAbs_Circle) return false;
            const gp_Circ ci = cv.Circle();
            if (!any) { c = ci.Location(); r = ci.Radius(); any = true; }
            else if (ci.Location().Distance(c) > 1e-7 || std::abs(ci.Radius() - r) > 1e-7) return false;
        }
        return any;
    };
    for (size_t fi = 0; fi < build.faces.size(); ++fi) {
        if (grids[fi].type != Surf::Plane) continue;
        const TopoDS_Face ff = TopoDS::Face(build.faces[fi].face.Oriented(TopAbs_FORWARD));
        const TopoDS_Wire outer = BRepTools::OuterWire(ff);
        if (outer.IsNull()) continue;
        std::vector<TopoDS_Wire> inner;
        for (TopExp_Explorer wx(ff, TopAbs_WIRE); wx.More(); wx.Next()) if (!wx.Current().IsSame(outer)) inner.push_back(TopoDS::Wire(wx.Current()));
        gp_Pnt c, oc;
        double r = 0, orad = 0;
        if (inner.size() != 1 || !circleCentre(inner[0], c, r)) continue;
        if (circleCentre(outer, oc, orad) && oc.Distance(c) < 1e-7) continue;
        const gp_Dir n = BRepAdaptor_Surface(ff, true).Plane().Axis().Direction();
        std::vector<gp_Dir> tested;
        for (TopExp_Explorer ex(outer, TopAbs_EDGE); ex.More(); ex.Next()) {
            const TopoDS_Edge e = TopoDS::Edge(ex.Current());
            if (BRep_Tool::Degenerated(e)) continue;
            BRepAdaptor_Curve cv(e);
            for (double at : {0.0, 0.5}) {
                gp_Vec d(c, cv.Value(cv.FirstParameter() + at * (cv.LastParameter() - cv.FirstParameter())));
                d -= gp_Vec(n) * d.Dot(gp_Vec(n));
                if (d.Magnitude() < 1e-9) continue;
                const gp_Dir m(gp_Vec(n).Crossed(d));
                bool seen = false;
                for (const gp_Dir& k : tested) if (std::abs(k.Dot(m)) > 1 - 1e-12) seen = true;
                if (seen) continue;
                tested.push_back(m);
                if (symmetricAbout((int)fi, c, m)) mirrors.push_back({c, m, (int)fi});
            }
        }
    }
    for (size_t k = 0; k < mirrors.size(); ++k) {
        const Mirror& mr = mirrors[k];
        auto side = [&](const gp_Pnt& p) { return gp_Vec(mr.c, p).Dot(gp_Vec(mr.m)); };
        for (size_t f = 0; f < build.faces.size(); ++f) {
            if ((int)f == mr.source) continue;
            const TopoDS_Face ff = TopoDS::Face(build.faces[f].face.Oriented(TopAbs_FORWARD));
            // Only faces the plane cuts in two.
            double lo = 1e300, hi = -1e300;
            for (TopExp_Explorer vx(ff, TopAbs_VERTEX); vx.More(); vx.Next()) { const double s = side(BRep_Tool::Pnt(TopoDS::Vertex(vx.Current()))); lo = std::min(lo, s); hi = std::max(hi, s); }
            Grid& g = grids[f];
            if (std::getenv("ANVIL_MIRRORS") && build.faces[f].id == std::getenv("ANVIL_MIRRORS"))
                std::printf("  mirror %zu on %s: type %d, sides %.6f..%.6f\n", k, build.faces[f].id.c_str(), (int)g.type, lo, hi);
            if (!(lo < -1e-7 && hi > 1e-7)) continue;
            if (g.type == Surf::Plane) {
                if (symmetricAbout((int)f, mr.c, mr.m)) mirrorsOf[(int)f].push_back((int)k);
                continue;
            }
            // A round wall beside the mirror's face, cut in two by the plane, takes a line on it: a column when its axis lies
            // in the plane (an arc dividing its own range gets an even count, the wall between two legs), a row when its
            // axis is square to the plane (a cylinder only, whose v is the distance along its axis: the arc that ends a
            // leg's slot, extruded across the leg).
            const bool blend = g.feature && (g.feature->kind == Kind::Fillet || g.feature->kind == Kind::Chamfer);
            if (blend || (g.type != Surf::Cylinder && g.type != Surf::Cone)) continue;
            bool beside = false;
            for (TopExp_Explorer ex(ff, TopAbs_EDGE); ex.More() && !beside; ex.Next())
                for (TopTools_ListOfShape::Iterator it(e2f.FindFromKey(ex.Current())); it.More(); it.Next()) if (faceIndex(it.Value()) == mr.source) beside = true;
            if (!beside) continue;
            BRepAdaptor_Surface s(ff, true);
            const gp_Ax1 axis = g.type == Surf::Cylinder ? s.Cylinder().Axis() : s.Cone().Axis();
            double u0, u1, v0, v1;
            BRepTools::UVBounds(ff, u0, u1, v0, v1);
            const bool middleOn = std::abs(side(s.Value(0.5 * (u0 + u1), 0.5 * (v0 + v1)))) < 1e-7;
            if (g.uniform && std::abs(axis.Direction().Dot(mr.m)) < 1e-9 && std::abs(side(axis.Location())) < 1e-7 && middleOn) g.evenCols = true;
            else if (g.type == Surf::Cylinder && std::abs(std::abs(axis.Direction().Dot(mr.m)) - 1) < 1e-9 && middleOn) {
                const double v = gp_Vec(axis.Location(), mr.c).Dot(gp_Vec(axis.Direction()));
                if (std::find_if(g.vs.begin(), g.vs.end(), [&](double r) { return std::abs(r - v) < 1e-9; }) == g.vs.end()) { g.vs.push_back(v); std::sort(g.vs.begin(), g.vs.end()); }
                g.useRows = true;
            }
        }
    }
    if (std::getenv("ANVIL_MIRRORS")) {
        for (const Mirror& mr : mirrors)
            std::printf("mirror of %s through (%.4f %.4f %.4f) normal (%.4f %.4f %.4f)\n", build.faces[mr.source].id.c_str(), mr.c.X(), mr.c.Y(), mr.c.Z(), mr.m.X(), mr.m.Y(), mr.m.Z());
        for (const auto& [f, ks] : mirrorsOf) std::printf("  carried across %s (%zu)\n", build.faces[f].id.c_str(), ks.size());
        for (size_t f = 0; f < grids.size(); ++f) if (grids[f].evenCols) std::printf("  even count on %s\n", build.faces[f].id.c_str());
    }
}

// The mirrors whose face is fi, as rays in its plane from the hole's centre both ways along each: plane coordinates
// scaled by su, sv as the face's points are.
std::vector<Builder::MirrorRay> Builder::mirrorRaysIn(int fi, const gp_Pln& pln, double su, double sv) const {
    std::vector<MirrorRay> out;
    const gp_Dir n = pln.Axis().Direction(), X = pln.XAxis().Direction(), Y = pln.YAxis().Direction();
    for (size_t k = 0; k < mirrors.size(); ++k) {
        if (mirrors[k].source != fi) continue;
        double u, v;
        ElSLib::Parameters(pln, mirrors[k].c, u, v);
        const gp_Vec d = gp_Vec(mirrors[k].m).Crossed(gp_Vec(n));
        double dx = d.Dot(gp_Vec(X)) * su, dy = d.Dot(gp_Vec(Y)) * sv;
        const double l = std::hypot(dx, dy);
        if (l < 1e-12) continue;
        dx /= l; dy /= l;
        out.push_back({u * su, v * sv, dx, dy, (int)k});
        out.push_back({u * su, v * sv, -dx, -dy, (int)k});
    }
    return out;
}

// A symmetry line arriving at point p of flat face fi (mirrorPoints) when fi is symmetric about the same plane: its way in
// fi's plane (scaled by su, sv), in place of any other line arriving there. Returns its mirror, or -1.
int Builder::mirrorArriving(int fi, const gp_Pln& pln, const gp_Pnt& p, double su, double sv, double& dx, double& dy) const {
    auto of = mirrorsOf.find(fi);
    if (of == mirrorsOf.end()) return -1;
    const int k = mirrorAtPoint(p);
    if (k < 0 || std::find(of->second.begin(), of->second.end(), k) == of->second.end()) return -1;
    const gp_Vec d = gp_Vec(mirrors[k].m).Crossed(gp_Vec(pln.Axis().Direction()));
    const double x = d.Dot(gp_Vec(pln.XAxis().Direction())) * su, y = d.Dot(gp_Vec(pln.YAxis().Direction())) * sv, l = std::hypot(x, y);
    if (l < 1e-12) return -1;
    dx = x / l; dy = y / l;
    return k;
}

void Builder::computeLines() {
    for (size_t i = 0; i < build.faces.size(); ++i) {
        Grid& g = grids[i];
        if (g.type == Surf::Plane) continue;
        const TopoDS_Face& f = build.faces[i].face;
        double u0, u1, v0, v1;
        BRepTools::UVBounds(f, u0, u1, v0, v1);
        double step = 2 * kPi / g.sides;
        auto addUniform = [&](std::vector<double>& out, double a, double b, double range) {
            int n = std::max(1, (int)std::lround(range / step));
            for (int k = 1; k < n; ++k) out.push_back(a + (b - a) * k / n);
        };
        if (g.type == Surf::Other) {
            // Without analytic knowledge of the angle range, divide lengths at the same chord size.
            BRepAdaptor_Surface a(f, true);
            bool angular = a.GetType() == GeomAbs_Torus || a.GetType() == GeomAbs_Sphere;
            // A revolve's torus or sphere: columns at the shared fixed angles (phase from resolveCoaxial), whatever piece
            // of the turn this face covers, plus the seam; others divide their own range.
            auto columns = [&] {
                if (!g.anchored) { addUniform(g.us, u0, u1, u1 - u0); return; }
                const int k0 = (int)std::floor((u0 - g.phase) / step) - 1, k1 = (int)std::ceil((u1 - g.phase) / step) + 1;
                for (int k = k0; k <= k1; ++k) { const double u = g.phase + k * step; if (u > u0 + 1e-7 && u < u1 - 1e-7) g.us.push_back(u); }
                for (double u = std::ceil(u0 / (2 * kPi)) * 2 * kPi; u < u1 - 1e-7; u += 2 * kPi) if (u > u0 + 1e-7) g.us.push_back(u);
            };
            if (g.sphere && v0 < -1e-6 && v1 > 1e-6) {
                // The equator gets its own row, because each hemisphere unwraps separately.
                columns();
                addUniform(g.vs, v0, 0, -v0);
                g.vs.push_back(0);
                addUniform(g.vs, 0, v1, v1);
                g.equatorCut = true;
            } else if (angular) {
                columns();
                addUniform(g.vs, v0, v1, v1 - v0);
            } else if (a.GetType() == GeomAbs_SurfaceOfExtrusion || a.GetType() == GeomAbs_SurfaceOfRevolution) {
                // Swept from a curve with no fixed radius, like an ellipse or spline. Side count means the same here as on an arc:
                // one column per so much turning of the curve. An extrusion is straight the other way, so it needs no rows.
                const bool extrusion = a.GetType() == GeomAbs_SurfaceOfExtrusion;
                Handle(Adaptor3d_Curve) curve = a.BasisCurve();
                const double c0 = extrusion ? u0 : v0, c1 = extrusion ? u1 : v1;
                double turning = 0;
                gp_Vec previous;
                for (int k = 0; k <= 96; ++k) {
                    gp_Pnt p;
                    gp_Vec d;
                    curve->D1(c0 + (c1 - c0) * k / 96, p, d);
                    if (d.Magnitude() < 1e-12) continue;
                    if (previous.Magnitude() > 0) turning += previous.Angle(d);
                    previous = d;
                }
                const int n = std::max(2, (int)std::lround(turning / step));
                std::vector<double>& along = extrusion ? g.us : g.vs;
                for (int k = 1; k < n; ++k) along.push_back(c0 + (c1 - c0) * k / n);
                if (extrusion) g.useRows = false;
                else columns();
            } else {
                // Anything else, like a sweep along a helix or spline: each way gets one line per so much turning, the
                // same rule as an arc's side count, taken from the most curved of three lines across the face. A way
                // that doesn't turn at all needs none, as an extrusion's straight way.
                auto turningAlong = [&](bool alongU, double at) {
                    double turning = 0;
                    gp_Vec previous;
                    for (int k = 0; k <= 192; ++k) {
                        gp_Pnt p;
                        gp_Vec du, dv;
                        const double t = k / 192.0;
                        a.D1(alongU ? u0 + (u1 - u0) * t : u0 + (u1 - u0) * at, alongU ? v0 + (v1 - v0) * at : v0 + (v1 - v0) * t, p, du, dv);
                        const gp_Vec d = alongU ? du : dv;
                        if (d.Magnitude() < 1e-12) continue;
                        if (previous.Magnitude() > 0) turning += previous.Angle(d);
                        previous = d;
                    }
                    return turning;
                };
                for (bool alongU : {true, false}) {
                    double turning = 0;
                    for (double at : {0.1, 0.5, 0.9}) turning = std::max(turning, turningAlong(alongU, at));
                    const int n = turning < step * 0.5 ? 1 : std::max(2, (int)std::lround(turning / step));
                    std::vector<double>& lines = alongU ? g.us : g.vs;
                    for (int k = 1; k < n; ++k) lines.push_back((alongU ? u0 : v0) + ((alongU ? u1 : v1) - (alongU ? u0 : v0)) * k / n);
                }
            }
        } else if (g.uniform) {
            int n = std::max(1, (int)std::lround((u1 - u0) / step));
            // A wall turning more than one side's step gets a column, though rounding asks for none: its edges get a point
            // in their middle anyway (curveNeedsMidpoint), and without the column joining them, triangles spanned the whole
            // arc, up to a step and a half (86 degrees at 6 sides, its UVs 10% off).
            if (n == 1 && u1 - u0 > step * (1 + 1e-9)) n = 2;
            if (g.evenCols && n % 2) ++n; // a column on the symmetry line through its middle (findMirrors)
            for (int k = 1; k < n; ++k) g.us.push_back(u0 + (u1 - u0) * k / n);
        } else {
            int k0 = (int)std::floor((u0 - g.phase) / step) - 1, k1 = (int)std::ceil((u1 - g.phase) / step) + 1;
            for (int k = k0; k <= k1; ++k) {
                double u = g.phase + k * step;
                if (u > u0 + 1e-7 && u < u1 - 1e-7) g.us.push_back(u);
            }
            // The main seam always gets a column, even where the loser's grid misses it.
            for (double u = std::fmod(u0, 2 * kPi) == 0 ? u0 : std::ceil(u0 / (2 * kPi)) * 2 * kPi; u < u1 - 1e-7; u += 2 * kPi)
                if (u > u0 + 1e-7) g.us.push_back(u);
            if (g.feature) {
                for (double deg : g.feature->extraSeamsDeg) {
                    double rel = (deg - g.feature->seamDeg) * kPi / 180.0;
                    rel = std::fmod(rel, 2 * kPi);
                    if (rel < 0) rel += 2 * kPi;
                    for (double u = rel + std::floor(u0 / (2 * kPi)) * 2 * kPi; u < u1 - 1e-7; u += 2 * kPi)
                        if (u > u0 + 1e-7) { g.us.push_back(u); g.cuts.push_back(u); }
                }
            }
        }
        std::sort(g.us.begin(), g.us.end());
        g.us.erase(std::unique(g.us.begin(), g.us.end(), [](double a, double b) { return std::abs(a - b) < 1e-7; }), g.us.end());
        std::sort(g.vs.begin(), g.vs.end());
        if (std::getenv("ANVIL_COLS")) {
            std::printf("cols %s type %d u %.4f..%.4f phase %.4f sides %d uniform %d:", build.faces[i].id.c_str(), (int)g.type, u0, u1, g.phase, g.sides, (int)g.uniform);
            for (double u : g.us) std::printf(" %.4f", u);
            std::printf("\n");
        }
    }
}

// A blend that goes all the way round a round wall, like a fillet round a hole, is one ring of equal quads: the wall's
// sides around (24 per turn when the wall has 24) by its rows across, the same everywhere. The kernel often stores
// it as several pieces, split where the faces it runs into change; meshing piece by piece made each split a border,
// with triangles round it and rows that didn't meet (F9 problem-183529). So the ring is meshed across those splits,
// straight from the pieces' surfaces. Its rims are divided only at its columns, so the wall and the faces on the other
// side meet it point for point, and every corner on a rim moves onto the nearest column (the faces there place it by
// projecting it onto their own surface, so they don't bend). Anything that isn't a closed ring keeps the old way.
void Builder::setupRings() {
    rings.clear();
    ringEdgeTs.clear();
    movedCorners.clear();
    ringOf.assign(build.faces.size(), -1);
    std::vector<std::vector<int>> facesAlong(e2f.Extent() + 1);
    for (int e = 1; e <= e2f.Extent(); ++e) {
        std::vector<int>& fs = facesAlong[e];
        for (TopTools_ListOfShape::Iterator it(e2f(e)); it.More(); it.Next()) { const int f = faceIndex(it.Value()); if (f >= 0 && std::find(fs.begin(), fs.end(), f) == fs.end()) fs.push_back(f); }
    }
    auto facesOf = [&](int e) -> const std::vector<int>& { return facesAlong[e]; };
    auto edgeOf = [&](int e) { return TopoDS::Edge(e2f.FindKey(e).Oriented(TopAbs_FORWARD)); };
    auto faceOf = [&](int f) { return TopoDS::Face(build.faces[f].face.Oriented(TopAbs_FORWARD)); };
    auto isBlend = [&](int f) { return grids[f].feature && (grids[f].feature->kind == Kind::Fillet || grids[f].feature->kind == Kind::Chamfer); };
    // Where, on edge e, face f's coordinate `axis` equals `at`: the edge parameter.
    auto crossing = [&](int e, int f, int axis, double at, double& tOut) {
        double t0, t1;
        Handle(Geom2d_Curve) pc = BRep_Tool::CurveOnSurface(edgeOf(e), faceOf(f), t0, t1);
        if (pc.IsNull()) return false;
        auto off = [&](double t) { const gp_Pnt2d p = pc->Value(t); return (axis == 0 ? p.X() : p.Y()) - at; };
        const int K = 96;
        double prevT = t0, prev = off(t0);
        for (int k = 1; k <= K; ++k) {
            const double t = t0 + (t1 - t0) * k / K, cur = off(t);
            if (prev * cur <= 0 && prev != cur) {
                double lo = prevT, hi = t, flo = prev;
                for (int it = 0; it < 60; ++it) { const double mid = 0.5 * (lo + hi), fm = off(mid); if (flo * fm <= 0) hi = mid; else { lo = mid; flo = fm; } }
                tOut = 0.5 * (lo + hi);
                return true;
            }
            prevT = t; prev = cur;
        }
        return false;
    };
    std::vector<char> taken(build.faces.size(), 0);
    const bool say = std::getenv("ANVIL_RINGS") != nullptr;
    for (size_t first = 0; first < build.faces.size(); ++first) {
        if (say && isBlend((int)first)) std::printf("ring? %s follows %d aligned %d %d taken %d\n", build.faces[first].id.c_str(), grids[first].follows, (int)grids[first].aligned[0], (int)grids[first].aligned[1], (int)taken[first]);
        if (taken[first] || !isBlend((int)first) || grids[first].follows < 0) continue;
        Ring ring;
        ring.wall = grids[first].follows;
        ring.axis = grids[first].aligned[0] ? 0 : grids[first].aligned[1] ? 1 : -1;
        if (ring.axis < 0) continue;
        // The pieces: blends of the same feature on the same wall, joined to this one edge to edge, so a fillet on both
        // rims of a wall makes two rings, not one with two loops.
        auto candidate = [&](int f) { return !taken[f] && isBlend(f) && grids[f].follows == ring.wall && grids[f].feature == grids[first].feature &&
                                             (grids[f].aligned[0] ? 0 : grids[f].aligned[1] ? 1 : -1) == ring.axis; };
        ring.pieces.push_back((int)first);
        taken[first] = 1;
        for (size_t at = 0; at < ring.pieces.size(); ++at)
            for (int e = 1; e <= e2f.Extent(); ++e) {
                const std::vector<int> fs = facesOf(e);
                if (std::find(fs.begin(), fs.end(), ring.pieces[at]) == fs.end()) continue;
                for (int f : fs) if (candidate(f)) { ring.pieces.push_back(f); taken[f] = 1; }
            }
        auto inRing = [&](int f) { return std::find(ring.pieces.begin(), ring.pieces.end(), f) != ring.pieces.end(); };
        const Grid& gw = grids[ring.wall];
        double wu0, wu1, wv0, wv1;
        BRepTools::UVBounds(faceOf(ring.wall), wu0, wu1, wv0, wv1);
        if ((gw.type != Surf::Cylinder && gw.type != Surf::Cone) || wu1 - wu0 < 2 * kPi - 1e-6) continue; // the wall must go all round
        // The rims: edges between the ring and its wall, and between the ring and any other face.
        std::vector<int> wallRim, otherRim;
        for (int e = 1; e <= e2f.Extent(); ++e) {
            if (BRep_Tool::Degenerated(edgeOf(e))) continue;
            int ringSide = 0, wallSide = 0, outside = 0;
            for (int f : facesOf(e)) { if (inRing(f)) ++ringSide; else if (f == ring.wall) ++wallSide; else ++outside; }
            if (ringSide == 1 && wallSide == 1 && outside == 0) wallRim.push_back(e);
            else if (ringSide == 1 && wallSide == 0 && outside == 1) otherRim.push_back(e);
        }
        // A closed loop round the wall: each corner of the wall rim ends two of its edges.
        TopTools_IndexedDataMapOfShapeListOfShape cornerEdges;
        for (int e : wallRim) {
            TopoDS_Vertex a, z;
            TopExp::Vertices(edgeOf(e), a, z);
            for (const TopoDS_Vertex& v : {a, z}) { if (!cornerEdges.Contains(v)) cornerEdges.Add(v, TopTools_ListOfShape()); cornerEdges.ChangeFromKey(v).Append(edgeOf(e)); }
        }
        bool closed = !wallRim.empty();
        for (int i = 1; i <= cornerEdges.Extent() && closed; ++i) closed = cornerEdges(i).Extent() == 2;
        if (say) std::printf("  wall %s, %zu pieces, wall rim %zu closed %d, other rim %zu\n", build.faces[ring.wall].id.c_str(), ring.pieces.size(), wallRim.size(), (int)closed, otherRim.size());
        if (!closed || otherRim.empty()) continue;
        // Rows: the lines across the first piece, plus one.
        const Grid& g0 = grids[ring.pieces.front()];
        ring.rows = (int)(ring.axis == 0 ? g0.vs.size() : g0.us.size()) + 1;
        // Columns: the wall's lines and its seam, each where it meets the wall rim, in the piece it falls in.
        std::vector<double> lines = gw.us;
        lines.push_back(wu0);
        std::sort(lines.begin(), lines.end());
        std::map<int, std::vector<double>> ts;
        bool ok = true;
        for (double c : lines) {
            RingColumn col;
            col.angle = c;
            bool found = false;
            for (int e : wallRim) {
                double t;
                if (!crossing(e, ring.wall, 0, c, t) && !crossing(e, ring.wall, 0, c + 2 * kPi, t) && !crossing(e, ring.wall, 0, c - 2 * kPi, t)) continue;
                for (int f : facesOf(e)) if (inRing(f)) col.piece = f;
                double b0, b1;
                Handle(Geom2d_Curve) pb = BRep_Tool::CurveOnSurface(edgeOf(e), faceOf(col.piece), b0, b1);
                const gp_Pnt2d q = pb->Value(t);
                col.at = ring.axis == 0 ? q.X() : q.Y();
                col.vWall = ring.axis == 0 ? q.Y() : q.X();
                col.wallPoint = BRepAdaptor_Curve(edgeOf(e)).Value(t);
                ts[e - 1].push_back(t);
                found = true;
                break;
            }
            for (int i = 1; i <= cornerEdges.Extent() && !found; ++i) { // the column runs through a corner, as the seam's often does
                const TopoDS_Vertex v = TopoDS::Vertex(cornerEdges.FindKey(i));
                if (std::abs(std::remainder(BRep_Tool::Parameters(v, faceOf(ring.wall)).X() - c, 2 * kPi)) > 1e-7) continue;
                for (int e : wallRim) {
                    TopoDS_Vertex a, z;
                    TopExp::Vertices(edgeOf(e), a, z);
                    if (!a.IsSame(v) && !z.IsSame(v)) continue;
                    for (int f : facesOf(e)) if (inRing(f)) col.piece = f;
                    const gp_Pnt2d q = BRep_Tool::Parameters(v, faceOf(col.piece));
                    col.at = ring.axis == 0 ? q.X() : q.Y();
                    col.vWall = ring.axis == 0 ? q.Y() : q.X();
                    col.wallPoint = BRep_Tool::Pnt(v);
                    found = true;
                    break;
                }
            }
            if (!found || col.piece < 0) { ok = false; break; }
            // Where that piece's line reaches the other rim.
            bool other = false;
            for (int e : otherRim) {
                const std::vector<int> fs = facesOf(e);
                double t;
                if (std::find(fs.begin(), fs.end(), col.piece) == fs.end() || !crossing(e, col.piece, ring.axis, col.at, t)) continue;
                // When the face beyond is a round wall on the same axis with its own columns, as a cone on the far side
                // of a fillet between it and a cylinder, the column ends on that wall's nearest column, so both keep
                // their grid. Only on the same axis do its columns stand at the same angles as the wall's: the round end
                // of the Tripod's leg, round another axis, pulled the counterbore fillet's columns askew until it folded.
                BRepAdaptor_Curve curve(edgeOf(e));
                BRepAdaptor_Surface ws(faceOf(ring.wall), true);
                const gp_Ax1 axis = gw.type == Surf::Cylinder ? ws.Cylinder().Axis() : ws.Cone().Axis();
                for (int x : fs) {
                    if (inRing(x) || (grids[x].type != Surf::Cylinder && grids[x].type != Surf::Cone) || grids[x].us.empty()) continue;
                    BRepAdaptor_Surface xs(faceOf(x), true);
                    const gp_Ax1 xAxis = grids[x].type == Surf::Cylinder ? xs.Cylinder().Axis() : xs.Cone().Axis();
                    if (!axis.IsParallel(xAxis, 1e-7) || !axis.IsCoaxial(xAxis.Direction().Dot(axis.Direction()) < 0 ? xAxis.Reversed() : xAxis, 1e-7, 1e-7)) continue;
                    // Half a side, on this rim: the ring's wall can be far wider. That wall's seam is one of its columns
                    // too: without it, the column there ended on its neighbor (tests/parts/fillet_ring_rim_past_far_edge.anv).
                    const double reach = kPi / std::max(3, gw.sides) * gp_Lin(axis).Distance(curve.Value(t));
                    double xu0, xu1, xv0, xv1, bestT = t, bestD = 1e300;
                    BRepTools::UVBounds(faceOf(x), xu0, xu1, xv0, xv1);
                    std::vector<double> beyond = grids[x].us;
                    beyond.push_back(xu0);
                    for (double c : beyond) {
                        double t2;
                        if (!crossing(e, x, 0, c, t2)) continue;
                        const double d = curve.Value(t2).Distance(curve.Value(t));
                        if (d < bestD) { bestD = d; bestT = t2; }
                    }
                    if (bestD < reach) t = bestT;
                }
                double b0, b1;
                Handle(Geom2d_Curve) pb = BRep_Tool::CurveOnSurface(edgeOf(e), faceOf(col.piece), b0, b1);
                const gp_Pnt2d q = pb->Value(t);
                col.vOther = ring.axis == 0 ? q.Y() : q.X();
                col.otherPoint = curve.Value(t);
                ts[e - 1].push_back(t);
                other = true;
                break;
            }
            if (!other) { ok = false; break; }
            ring.columns.push_back(col);
        }
        if (say) std::printf("  columns ok %d, %zu columns\n", (int)ok, ring.columns.size());
        if (!ok || ring.columns.size() < 3) continue;
        // The other rim also keeps what the faces beyond it put there: where their lines cross it, and their corners, as
        // the user drew the Tripod's counterbore fillet, the leg's round end's column running on to its rim and the leg's
        // side meeting the round end at a real corner on it. The ring's last row then has those points (meshRing). A
        // point within a fifth of a column of a column's end is that end instead, as before, never a sliver beside it.
        double spacing = 0;
        for (size_t j = 0; j < ring.columns.size(); ++j) spacing += ring.columns[j].otherPoint.Distance(ring.columns[(j + 1) % ring.columns.size()].otherPoint);
        spacing /= ring.columns.size();
        auto nearEnd = [&](const gp_Pnt& p) { for (const RingColumn& col : ring.columns) if (p.Distance(col.otherPoint) < 0.2 * spacing) return true; return false; };
        {
            BRepAdaptor_Surface ws(faceOf(ring.wall), true);
            const gp_Ax1 axis = gw.type == Surf::Cylinder ? ws.Cylinder().Axis() : ws.Cone().Axis();
            for (int e : otherRim) {
                BRepAdaptor_Curve curve(edgeOf(e));
                for (int x : facesOf(e)) {
                    const Grid& gx = grids[x];
                    if (inRing(x) || x == ring.wall || gx.type == Surf::Plane) continue;
                    if (gx.type == Surf::Cylinder || gx.type == Surf::Cone) { // a coaxial wall's columns are the column ends already
                        BRepAdaptor_Surface xs(faceOf(x), true);
                        const gp_Ax1 xAxis = gx.type == Surf::Cylinder ? xs.Cylinder().Axis() : xs.Cone().Axis();
                        if (axis.IsParallel(xAxis, 1e-7) && axis.IsCoaxial(xAxis.Direction().Dot(axis.Direction()) < 0 ? xAxis.Reversed() : xAxis, 1e-7, 1e-7)) continue;
                    }
                    double t0, t1;
                    Handle(Geom2d_Curve) pc = BRep_Tool::CurveOnSurface(edgeOf(e), faceOf(x), t0, t1);
                    if (pc.IsNull()) continue;
                    BRepAdaptor_Surface xs(faceOf(x), true);
                    std::vector<gp_Pnt> kept;
                    // Every crossing, not just the first (a column can cross a rim edge going round a hole twice), but only
                    // of a line meeting the rim nearly square, as a flat face carries on only such a line: one at a slant
                    // would end in a sliver. Never within a fifth of a column of another point.
                    auto crossings = [&](const std::vector<double>& lines, int along) {
                        const int K = 96;
                        for (double at : lines) {
                            auto off = [&](double t) { const gp_Pnt2d p = pc->Value(t); return (along == 0 ? p.X() : p.Y()) - at; };
                            double prevT = t0, prev = off(t0);
                            for (int k = 1; k <= K; ++k) {
                                const double t = t0 + (t1 - t0) * k / K, cur = off(t);
                                if (prev * cur < 0) {
                                    double lo = prevT, hi = t, flo = prev;
                                    for (int it = 0; it < 60; ++it) { const double mid = 0.5 * (lo + hi), fm = off(mid); if (flo * fm <= 0) hi = mid; else { lo = mid; flo = fm; } }
                                    const double tc = 0.5 * (lo + hi);
                                    const gp_Pnt2d q = pc->Value(tc);
                                    gp_Pnt sp; gp_Vec du, dv, tan;
                                    xs.D1(q.X(), q.Y(), sp, du, dv);
                                    curve.D1(tc, sp, tan);
                                    const gp_Vec way = along == 0 ? dv : du;
                                    const bool square = way.Magnitude() > 1e-12 && tan.Magnitude() > 1e-12 && std::abs(way.Normalized().Dot(tan.Normalized())) < 0.5;
                                    const gp_Pnt at3 = curve.Value(tc);
                                    bool crowded = nearEnd(at3);
                                    for (const gp_Pnt& o : kept) if (o.Distance(at3) < 0.2 * spacing) crowded = true;
                                    if (square && !crowded) { ts[e - 1].push_back(tc); kept.push_back(at3); }
                                }
                                prevT = t; prev = cur;
                            }
                        }
                    };
                    crossings(gx.us, 0);
                    if (gx.useRows) crossings(gx.vs, 1);
                }
            }
        }
        ring.otherRim = otherRim;
        // Every corner on the wall rim moves onto the nearest column point on it, which then stands for that point; on the
        // other rim only a corner that near a column's end (nearEnd).
        auto moveCorners = [&](const std::vector<int>& rim, bool wallSide) {
            for (int e : rim) {
                TopoDS_Vertex a, z;
                TopExp::Vertices(edgeOf(e), a, z);
                for (const TopoDS_Vertex& v : {a, z}) {
                    bool done = false;
                    for (const MovedCorner& m : movedCorners) if (m.corner.IsSame(v)) done = true;
                    if (done) continue;
                    const gp_Pnt p = BRep_Tool::Pnt(v);
                    if (!wallSide && !nearEnd(p)) continue;
                    const RingColumn* best = nullptr;
                    for (const RingColumn& col : ring.columns)
                        if (!best || p.Distance(wallSide ? col.wallPoint : col.otherPoint) < p.Distance(wallSide ? best->wallPoint : best->otherPoint)) best = &col;
                    const gp_Pnt to = wallSide ? best->wallPoint : best->otherPoint;
                    if (to.Distance(p) < 1e-12) continue;
                    movedCorners.push_back({v, to, wallSide ? ring.wall : -1});
                    for (int r : rim) {
                        auto it = ts.find(r - 1);
                        if (it == ts.end()) continue;
                        BRepAdaptor_Curve curve(edgeOf(r));
                        it->second.erase(std::remove_if(it->second.begin(), it->second.end(), [&](double t) { return curve.Value(t).Distance(to) < 1e-12; }), it->second.end());
                    }
                }
            }
        };
        moveCorners(wallRim, true);
        moveCorners(otherRim, false);
        for (int e : wallRim) ringEdgeTs[e - 1] = ts[e - 1];
        for (int e : otherRim) ringEdgeTs[e - 1] = ts[e - 1];
        for (int f : ring.pieces) ringOf[f] = (int)rings.size();
        rings.push_back(ring);
    }
}

// The ring's quads: its columns by its rows, rows evenly spaced across each column on its piece's surface, rims taken
// from the edges so neighbors meet them exactly. One island, opened at the wall's seam.
bool Builder::meshRing(const Ring& ring, GameMesh& piece) {
    const int nc = (int)ring.columns.size(), nr = ring.rows;
    auto edgePoint = [&](const gp_Pnt& want) { // the rim point exactly as the edges have it
        gp_Pnt best = want;
        double bestD = 1e300;
        for (const EdgeData& d : edges) for (const gp_Pnt& p : d.pts) { const double dd = p.SquareDistance(want); if (dd < bestD) { bestD = dd; best = p; } }
        return best;
    };
    std::vector<std::vector<gp_Pnt>> pts(nc, std::vector<gp_Pnt>(nr + 1));
    std::vector<std::vector<gp_Dir>> nrm(nc, std::vector<gp_Dir>(nr + 1));
    for (int j = 0; j < nc; ++j) {
        const RingColumn& col = ring.columns[j];
        const TopoDS_Face face = build.faces[col.piece].face;
        BRepAdaptor_Surface s(face, true);
        const bool flip = face.Orientation() == TopAbs_REVERSED;
        for (int k = 0; k <= nr; ++k) {
            const double across = col.vWall + (col.vOther - col.vWall) * k / nr;
            gp_Pnt p; gp_Vec du, dv;
            s.D1(ring.axis == 0 ? col.at : across, ring.axis == 0 ? across : col.at, p, du, dv);
            gp_Vec n = du.Crossed(dv);
            if (n.Magnitude() < 1e-300) n = gp_Vec(0, 0, 1);
            if (flip) n.Reverse();
            nrm[j][k] = gp_Dir(n);
            pts[j][k] = k == 0 ? edgePoint(col.wallPoint) : k == nr ? edgePoint(col.otherPoint) : p;
        }
    }
    // Unrolled as a cone unrolls: each row an arc, rows spaced by their real distance across, every row turning through
    // the same angle, taken from how fast the rows' lengths change across the ring (a least-squares fit). That's exact
    // for a cone, a rectangle for a cylinder, and close for a fillet, whose true shape can't lie flat; along each row the
    // points keep their real spacing. It can't fold, by construction. Laying cells one after another from their edge
    // lengths drifted on doubly curved fillets until it folded over itself (random part blend_check_1).
    std::vector<std::vector<double>> flatX(nc + 1, std::vector<double>(nr + 1)), flatY(nc + 1, std::vector<double>(nr + 1));
    std::vector<double> rowLen(nr + 1, 0), across(nr + 1, 0);           // each row's length round the ring; distance from the wall rim
    std::vector<std::vector<double>> along(nc + 1, std::vector<double>(nr + 1, 0)); // distance along each row to each column
    for (int k = 0; k <= nr; ++k) {
        for (int j = 0; j < nc; ++j) along[j + 1][k] = along[j][k] + pts[j][k].Distance(pts[(j + 1) % nc][k]);
        rowLen[k] = std::max(along[nc][k], 1e-300);
        if (k) { double d = 0; for (int j = 0; j < nc; ++j) d += pts[j][k].Distance(pts[j][k - 1]); across[k] = across[k - 1] + d / nc; }
    }
    double meanY = 0, meanL = 0;
    for (int k = 0; k <= nr; ++k) { meanY += across[k]; meanL += rowLen[k]; }
    meanY /= nr + 1; meanL /= nr + 1;
    double cov = 0, var = 0;
    for (int k = 0; k <= nr; ++k) { cov += (across[k] - meanY) * (rowLen[k] - meanL); var += (across[k] - meanY) * (across[k] - meanY); }
    const double theta = var > 0 ? cov / var : 0;      // the angle every row turns through, signed: negative when rows shrink outward
    const double base = meanL - theta * meanY;          // the fitted length of the row at the wall rim
    // Row k is an arc of radius (base + theta y) / theta about (0, -base / theta); a point a fraction f along it turns
    // phi = theta f. Written so theta = 0 gives the straight rectangle, without dividing by it.
    auto layoutAlong = [&](double at, int k, double from, double& x, double& y) {
        // A fitted length can only fall to zero on a ring running into a point; it never lays a row inside out.
        const double f = (at - from) / rowLen[k], rho = std::max(base + theta * across[k], 1e-3 * rowLen[k]), phi = theta * f;
        const double sinc = std::abs(phi) < 1e-8 ? 1 : std::sin(phi) / phi;           // sin(phi) / phi
        const double half = std::abs(phi) < 1e-8 ? 0.5 * phi : (1 - std::cos(phi)) / phi; // (1 - cos(phi)) / phi
        x = rho * f * sinc;
        y = across[k] - rho * f * half;
    };
    auto layout = [&](int j, int k, double from, double& x, double& y) { layoutAlong(along[j][k], k, from, x, y); };
    // The other rim's points between two columns' ends (setupRings keeps the faces beyond's corners and line crossings),
    // in order round the wall: that column's last cell takes them, one polygon instead of a quad.
    std::vector<std::vector<std::pair<double, gp_Pnt>>> extra(nc); // per column: (fraction of the way to the next, point)
    {
        // The other rim as one loop of points, its edges chained end to end, then each column's points are those between
        // its end and the next column's, in the order the loop has them (an angle round the wall can't be trusted on a
        // rim that winds), placed by their length along it.
        std::vector<int> left = ring.otherRim;
        std::vector<gp_Pnt> loop;
        while (!left.empty()) {
            bool joined = false;
            for (size_t i = 0; i < left.size() && !joined; ++i) {
                std::vector<gp_Pnt> ps = edges[left[i] - 1].pts;
                if (ps.empty()) { left.erase(left.begin() + i); joined = true; break; }
                if (!loop.empty()) {
                    if (ps.back().Distance(loop.back()) < 1e-9) std::reverse(ps.begin(), ps.end());
                    if (ps.front().Distance(loop.back()) >= 1e-9) continue;
                    ps.erase(ps.begin());
                }
                loop.insert(loop.end(), ps.begin(), ps.end());
                left.erase(left.begin() + i);
                joined = true;
            }
            if (!joined) { loop.clear(); break; } // not one chain: no extra points, as before
        }
        if (loop.size() > 1 && loop.front().Distance(loop.back()) < 1e-9) loop.pop_back();
        const int n = (int)loop.size();
        std::vector<int> at(nc, -1);
        for (int j = 0; j < nc && n; ++j) {
            const gp_Pnt e = edgePoint(ring.columns[j].otherPoint);
            for (int i = 0; i < n; ++i) if (loop[i].Distance(e) < 1e-9) at[j] = i;
        }
        bool found = n > 0;
        for (int j = 0; j < nc; ++j) if (at[j] < 0) found = false;
        if (found) {
            // The loop's way: the one from column 0 to column 1 without passing another column's end.
            int step = 1;
            for (int i = (at[0] + 1) % n; i != at[0]; i = (i + 1) % n) {
                if (i == at[1]) break;
                if (std::find(at.begin(), at.end(), i) != at.end()) { step = n - 1; break; }
            }
            for (int j = 0; j < nc; ++j) {
                std::vector<gp_Pnt> between{loop[at[j]]};
                for (int i = (at[j] + step) % n; i != at[(j + 1) % nc]; i = (i + step) % n) {
                    if (std::find(at.begin(), at.end(), i) != at.end()) { between.clear(); break; } // out of order: none
                    between.push_back(loop[i]);
                }
                if (between.size() < 2) continue;
                between.push_back(loop[at[(j + 1) % nc]]);
                std::vector<double> len(between.size(), 0);
                for (size_t i = 1; i < between.size(); ++i) len[i] = len[i - 1] + between[i].Distance(between[i - 1]);
                for (size_t i = 1; i + 1 < between.size(); ++i) extra[j].push_back({len[i] / std::max(len.back(), 1e-300), between[i]});
            }
        }
        if (std::getenv("ANVIL_RINGS"))
            for (int j = 0; j < nc; ++j) {
                std::printf("  column %d at %.4f:", j, ring.columns[j].angle);
                for (const auto& [f, p] : extra[j]) std::printf(" %.3f", f);
                std::printf("\n");
            }
    }
    // A ring whose rows grow faster than it is wide turns past a full circle once flat and would cover itself: then it's
    // cut into the fewest equal pieces that each turn less than one, along the wall's columns.
    int count = 1;
    std::vector<int> starts{0, nc};
    for (; count < nc; ++count) {
        starts.assign(1, 0);
        for (int p = 1; p <= count; ++p) starts.push_back((int)std::lround((double)nc * p / count));
        double widest = 0;
        for (int p = 0; p < count; ++p)
            for (int k = 0; k <= nr; ++k) widest = std::max(widest, std::abs(theta) * (along[starts[p + 1]][k] - along[starts[p]][k]) / rowLen[k]);
        if (widest < 2 * kPi) break;
    }
    if (count == nc) { starts.clear(); for (int p = 0; p <= nc; ++p) starts.push_back(p); }
    auto unroll = [&](int from, int to) {
        for (int j = from; j <= to; ++j)
            for (int k = 0; k <= nr; ++k) layout(j, k, along[from][k], flatX[j][k], flatY[j][k]);
    };
    const int firstIsland = (int)piece.islands.size();
    for (int p = 0; p < count; ++p) {
        Island is;
        is.face = ring.pieces.front();
        is.id = build.faces[ring.pieces.front()].id + (count > 1 ? "#" + std::to_string(p + 1) : "");
        piece.islands.push_back(is);
        if (p > 0) { // the cut shows as a seam
            const int j = starts[p];
            for (int k = 0; k < nr; ++k) { const gp_Pnt& a = pts[j % nc][k]; const gp_Pnt& b = pts[j % nc][k + 1]; piece.cutSegs.push_back({a.X(), a.Y(), a.Z(), b.X(), b.Y(), b.Z()}); }
        }
    }
    for (int p = 0; p < count; ++p) {
        const int from = starts[p], to = starts[p + 1];
        unroll(from, to);
        std::vector<std::vector<uint32_t>> vi(to - from + 1, std::vector<uint32_t>(nr + 1));
        for (int j = from; j <= to; ++j) // the last column repeats the next piece's first, opened at the cut
            for (int k = 0; k <= nr; ++k) {
                Vert v{};
                const gp_Pnt& pt = pts[j % nc][k];
                const gp_Dir& n = nrm[j % nc][k];
                v.p[0] = pt.X(); v.p[1] = pt.Y(); v.p[2] = pt.Z();
                v.n[0] = n.X(); v.n[1] = n.Y(); v.n[2] = n.Z();
                v.flat[0] = flatX[j][k];
                v.flat[1] = flatY[j][k];
                vi[j - from][k] = (uint32_t)piece.verts.size();
                piece.verts.push_back(v);
            }
        for (int j = from; j < to; ++j)
            for (int k = 0; k < nr; ++k) {
                uint32_t a = vi[j - from][k], b = vi[j + 1 - from][k], c = vi[j + 1 - from][k + 1], d = vi[j - from][k + 1];
                const gp_Vec e1(pts[j % nc][k], pts[(j + 1) % nc][k]), e2(pts[j % nc][k], pts[j % nc][k + 1]);
                const bool outward = e1.Crossed(e2).Dot(gp_Vec(nrm[j % nc][k])) >= 0;
                if (k == nr - 1 && !extra[j % nc].empty()) {
                    // The last cell with the other rim's points between its corners: a fan of one cell, one polygon.
                    std::vector<uint32_t> poly{a, b, c};
                    const auto& list = extra[j % nc];
                    for (auto it = list.rbegin(); it != list.rend(); ++it) {
                        const double f = it->first;
                        Vert v{};
                        v.p[0] = it->second.X(); v.p[1] = it->second.Y(); v.p[2] = it->second.Z();
                        const gp_Vec n = gp_Vec(nrm[j % nc][nr]) * (1 - f) + gp_Vec(nrm[(j + 1) % nc][nr]) * f;
                        const gp_Dir nd = n.Magnitude() > 1e-12 ? gp_Dir(n) : nrm[j % nc][nr];
                        v.n[0] = nd.X(); v.n[1] = nd.Y(); v.n[2] = nd.Z();
                        layoutAlong(along[j][nr] + f * (along[j + 1][nr] - along[j][nr]), nr, along[from][nr], v.flat[0], v.flat[1]);
                        poly.push_back((uint32_t)piece.verts.size());
                        piece.verts.push_back(v);
                    }
                    poly.push_back(d);
                    if (!outward) std::reverse(poly.begin() + 1, poly.end());
                    for (size_t q = 1; q + 1 < poly.size(); ++q) {
                        piece.idx.insert(piece.idx.end(), {poly[0], poly[q], poly[q + 1]});
                        piece.triFace.push_back(ring.columns[j % nc].piece);
                        piece.triIsland.push_back(firstIsland + p);
                        piece.triCell.push_back(j * 1000 + k);
                    }
                    continue;
                }
                if (!outward) std::swap(b, d); // face out, as the surface does
                for (const std::array<uint32_t, 3>& t : {std::array<uint32_t, 3>{a, b, c}, std::array<uint32_t, 3>{a, c, d}}) {
                    piece.idx.insert(piece.idx.end(), t.begin(), t.end());
                    piece.triFace.push_back(ring.columns[j % nc].piece);
                    piece.triIsland.push_back(firstIsland + p);
                    piece.triCell.push_back(j * 1000 + k);
                }
            }
    }
    return true;
}

// A hole in a cylinder wall, as where a crossing tube joins it, is boxed the way it's modelled by hand: the wall's
// columns stop at a box of grid lines round it, rows at the box's top and bottom run all round the wall as edge loops,
// and inside the box a ring joins the hole to the box (meshFace). So the crossing tube's lines alone divide the hole,
// keeping that tube's own quads clean, and carry on onto the wall. Rows are added inside the box until its outline has
// as many points as the hole, so the ring is one quad per hole point. A hole too near the wall's ends or seam, or
// overlapping another box, keeps the old way.
void Builder::setupHoleBoxes() {
    boxRefs.clear();
    for (size_t fi = 0; fi < build.faces.size(); ++fi) {
        Grid& g = grids[fi];
        if ((g.type != Surf::Cylinder && g.type != Surf::Cone) || g.uniform || ringOf[fi] >= 0 || g.us.size() < 2 || g.sides < 3) continue;
        const TopoDS_Face ff = TopoDS::Face(build.faces[fi].face.Oriented(TopAbs_FORWARD));
        double fu0, fu1, fv0, fv1;
        BRepTools::UVBounds(ff, fu0, fu1, fv0, fv1);
        const TopoDS_Wire outerWire = BRepTools::OuterWire(ff);
        const double du = 2 * kPi / g.sides;
        for (TopExp_Explorer wx(ff, TopAbs_WIRE); wx.More(); wx.Next()) {
            if (wx.Current().IsSame(outerWire)) continue;
            std::vector<std::pair<double, double>> pts;
            std::vector<int> holeEdges;
            bool ok = true;
            for (TopExp_Explorer ex(wx.Current(), TopAbs_EDGE); ex.More() && ok; ex.Next()) {
                const TopoDS_Edge e = TopoDS::Edge(ex.Current());
                const int idx = e2f.FindIndex(e);
                double a, b;
                Handle(Geom2d_Curve) pc = idx > 0 ? BRep_Tool::CurveOnSurface(e, ff, a, b) : Handle(Geom2d_Curve)();
                if (pc.IsNull() || BRep_Tool::IsClosed(e, ff)) { ok = false; break; }
                holeEdges.push_back(idx - 1);
                for (int k = 0; k <= 24; ++k) { const gp_Pnt2d q = pc->Value(a + (b - a) * k / 24.0); pts.push_back({q.X(), q.Y()}); }
            }
            if (!ok || pts.empty()) continue;
            for (auto& p : pts) p.first += 2 * kPi * std::round((pts[0].first - p.first) / (2 * kPi)); // one turn, as the hole is small
            double hu0 = 1e300, hu1 = -1e300, hv0 = 1e300, hv1 = -1e300;
            for (const auto& p : pts) { hu0 = std::min(hu0, p.first); hu1 = std::max(hu1, p.first); hv0 = std::min(hv0, p.second); hv1 = std::max(hv1, p.second); }
            double shift = 0;
            while (0.5 * (hu0 + hu1) + shift < fu0) shift += 2 * kPi;
            while (0.5 * (hu0 + hu1) + shift > fu1) shift -= 2 * kPi;
            hu0 += shift; hu1 += shift;
            // The nearest columns outside the hole by at least a quarter of a column, and rows half a column's width off it.
            double ua = -1e300, ub = 1e300;
            for (double c : g.us) { if (c <= hu0 - 0.25 * du && c > ua) ua = c; if (c >= hu1 + 0.25 * du && c < ub) ub = c; }
            // A row already near where the box's top or bottom would go is used instead of a new one, so boxes at
            // nearly the same height share their loops rather than crowding the wall with rows a hair apart.
            const double margin = 0.5 * du * g.su;
            auto nearRow = [&](double want, double lo, double hi) {
                double best = want, gap = 1e300;
                for (double r : g.vs) if (r >= lo && r <= hi && std::abs(r - want) < gap) { gap = std::abs(r - want); best = r; }
                return best;
            };
            const double va = nearRow(hv0 - margin, hv0 - 2 * margin, hv0 - 0.25 * margin), vb = nearRow(hv1 + margin, hv1 + 0.25 * margin, hv1 + 2 * margin);
            if (ua < -1e299 || ub > 1e299 || va <= fv0 + 1e-9 || vb >= fv1 - 1e-9) continue;
            bool clash = false;
            for (const Grid::Box& b : g.boxes) if (!(ub <= b.u0 || ua >= b.u1 || vb <= b.v0 || va >= b.v1)) clash = true;
            if (clash) continue;
            g.boxes.push_back({ua, ub, va, vb});
            for (int e : holeEdges) g.boxedEdges.insert(e);
            for (double r : {va, vb}) if (std::find(g.vs.begin(), g.vs.end(), r) == g.vs.end()) g.vs.push_back(r);
            std::sort(g.vs.begin(), g.vs.end());
            g.useRows = true;
            boxRefs.push_back({(int)fi, (int)g.boxes.size() - 1, holeEdges});
        }
    }
}

// With each boxed hole divided only by the faces beyond it, as they stand now, rows are added inside its box until the
// box's outline has as many points: two a row, one on each side. Runs with the spreading, since the faces beyond can
// still gain points; rows are only ever added, so it ends. Returns whether any was.
bool Builder::fitBoxRows() {
    bool grew = false;
    for (const BoxRef& p : boxRefs) {
        Grid& g = grids[p.face];
        const Grid::Box& b = g.boxes[p.box];
        int hole = 0;
        for (int e : p.edges) hole += (int)edges[e].ts.size() - 1;
        int cols = 0, rows = 0;
        for (double c : g.us) if (c > b.u0 + 1e-9 && c < b.u1 - 1e-9) ++cols;
        for (double r : g.vs) if (r > b.v0 + 1e-9 && r < b.v1 - 1e-9) ++rows;
        const int outline = 2 * (cols + 1) + 2 * (rows + 1);
        const int more = (hole - outline) / 2;
        if (more <= 0) continue;
        grew = true;
        // At equal steps across the box; where another box already put rows inside, into the widest gaps between them.
        if (rows == 0) {
            for (int k = 1; k <= more; ++k) g.vs.push_back(b.v0 + (b.v1 - b.v0) * k / (more + 1));
        } else {
            std::vector<double> inside{b.v0};
            for (double r : g.vs) if (r > b.v0 + 1e-9 && r < b.v1 - 1e-9) inside.push_back(r);
            inside.push_back(b.v1);
            for (int k = 0; k < more; ++k) {
                size_t widest = 0;
                for (size_t i = 0; i + 1 < inside.size(); ++i) if (inside[i + 1] - inside[i] > inside[widest + 1] - inside[widest]) widest = i;
                const double v = 0.5 * (inside[widest] + inside[widest + 1]);
                inside.insert(inside.begin() + widest + 1, v);
                g.vs.push_back(v);
            }
        }
        std::sort(g.vs.begin(), g.vs.end());
    }
    return grew;
}

// Whether an open curve no grid line crosses needs a point in its middle (discretizeEdges): when a face's loop through it
// has only one other edge (it would collapse to a sliver), or when it turns by half a step of its finest round face's
// count or more (lround(turning / step) >= 1, the rule that gives a curve its columns). Without a round face to take a
// step from, it keeps one, as before.
bool Builder::curveNeedsMidpoint(const EdgeData& d) const {
    double step = 1e300;
    for (int f : d.faces) {
        const Grid& g = grids[f];
        if (g.type != Surf::Plane && g.sides >= 3) step = std::min(step, 2 * kPi / g.sides);
        const TopoDS_Face ff = TopoDS::Face(build.faces[f].face.Oriented(TopAbs_FORWARD));
        for (TopExp_Explorer wx(ff, TopAbs_WIRE); wx.More(); wx.Next()) {
            int count = 0;
            bool here = false;
            for (TopExp_Explorer ex(wx.Current(), TopAbs_EDGE); ex.More(); ex.Next()) {
                if (BRep_Tool::Degenerated(TopoDS::Edge(ex.Current()))) continue;
                ++count;
                if (ex.Current().IsSame(d.edge)) here = true;
            }
            if (here && count <= 2) return true;
        }
    }
    if (step > 1e299) return true;
    BRepAdaptor_Curve c(d.edge);
    const double t0 = c.FirstParameter(), t1 = c.LastParameter();
    double turning = 0;
    gp_Vec previous;
    for (int k = 0; k <= 32; ++k) {
        gp_Pnt p;
        gp_Vec v;
        c.D1(t0 + (t1 - t0) * k / 32, p, v);
        if (v.Magnitude() < 1e-12) continue;
        if (previous.Magnitude() > 0) turning += previous.Angle(v);
        previous = v;
    }
    return turning >= 0.5 * step;
}

// The kernel can leave an edge under a micron long between two corners (0.7 microns between a cut ball and a flat wall in
// tests/parts/tiny_edge_beside_blend.anv). The faces along it merged its ends, each keeping one of the two points, while
// a face that only touches one end kept that one, so the mesh tore. Such corners are joined once for the whole part, so
// every edge that ends at any of them ends at the same point.
// It goes by where the corners are once joined, until none is left: a join moves a corner, which can bring the next edge
// under a micron (0.57 and 1.13 microns side by side in tests/parts/tiny_edges_in_a_row.anv).
void Builder::joinTinyEdges() {
    joinedCorners.clear();
    for (bool again = true; again;) {
        again = false;
        for (int e = 1; e <= e2f.Extent(); ++e) {
            const TopoDS_Edge edge = TopoDS::Edge(e2f.FindKey(e).Oriented(TopAbs_FORWARD));
            if (BRep_Tool::Degenerated(edge)) continue;
            TopoDS_Vertex a, b;
            TopExp::Vertices(edge, a, b);
            if (a.IsNull() || b.IsNull()) continue;
            const TopoDS_Vertex keep = standIn(a), drop = standIn(b);
            if (keep.IsSame(drop) || BRep_Tool::Pnt(keep).Distance(BRep_Tool::Pnt(drop)) >= kSamePoint || !staysAtItsEnd(edge)) continue;
            for (auto& [corner, to] : joinedCorners) if (to.IsSame(drop)) to = keep;
            joinedCorners.push_back({drop, keep});
            again = true;
        }
    }
}

// Whether an edge is short, not a loop that nearly closes.
bool Builder::staysAtItsEnd(const TopoDS_Edge& edge) const {
    BRepAdaptor_Curve c(edge);
    const gp_Pnt start = c.Value(c.FirstParameter());
    for (int k = 1; k <= 8; ++k) if (start.Distance(c.Value(c.FirstParameter() + (c.LastParameter() - c.FirstParameter()) * k / 8.0)) >= 2 * kSamePoint) return false;
    return true;
}

TopoDS_Vertex Builder::standIn(const TopoDS_Vertex& v) const {
    for (const auto& [corner, to] : joinedCorners) if (corner.IsSame(v)) return to;
    return v;
}

// Where a corner is in the mesh: the point it's joined to (joinTinyEdges), or where a ring moved it (setupRings).
gp_Pnt Builder::cornerPoint(const TopoDS_Vertex& v) const {
    const TopoDS_Vertex corner = standIn(v);
    gp_Pnt p = BRep_Tool::Pnt(corner);
    for (const MovedCorner& m : movedCorners) if (standIn(m.corner).IsSame(corner)) p = m.to;
    return p;
}

void Builder::discretizeEdges() {
    edges.clear();
    edges.resize(e2f.Extent());
    for (int e = 1; e <= e2f.Extent(); ++e) {
        EdgeData& d = edges[e - 1];
        d.edge = TopoDS::Edge(e2f.FindKey(e).Oriented(TopAbs_FORWARD));
        for (TopTools_ListOfShape::Iterator it(e2f(e)); it.More(); it.Next()) {
            int f = faceIndex(it.Value());
            if (f >= 0 && std::find(d.faces.begin(), d.faces.end(), f) == d.faces.end()) d.faces.push_back(f);
        }
        d.degenerate = BRep_Tool::Degenerated(d.edge);
        double t0, t1;
        BRep_Tool::Range(d.edge, t0, t1);
        std::vector<double> ts{t0, t1};
        bool hasCurve = !d.degenerate;
        // A ring's rim is divided at the ring's columns and nowhere else, so both sides meet it point for point.
        const auto ringTs = ringEdgeTs.find(e - 1);
        if (ringTs != ringEdgeTs.end()) {
            d.ts = ringTs->second;
            d.ts.push_back(t0);
            d.ts.push_back(t1);
            std::sort(d.ts.begin(), d.ts.end());
            d.ts.erase(std::unique(d.ts.begin(), d.ts.end(), [&](double a, double b) { return b - a < 1e-9 * std::max(1.0, t1 - t0); }), d.ts.end());
            d.ts.front() = t0; d.ts.back() = t1;
            BRepAdaptor_Curve c(d.edge);
            d.pts.resize(d.ts.size());
            for (size_t i = 0; i < d.ts.size(); ++i) d.pts[i] = c.Value(d.ts[i]);
            TopoDS_Vertex rf, rl;
            TopExp::Vertices(d.edge, rf, rl);
            d.pts.front() = cornerPoint(rf);
            d.pts.back() = cornerPoint(rl);
            continue;
        }
        if (hasCurve) {
            BRepAdaptor_Curve c(d.edge);
            d.isLine = c.GetType() == GeomAbs_Line;
        }
        for (int f : d.faces) {
            const Grid& g = grids[f];
            if (g.type == Surf::Plane || g.boxedEdges.count(e - 1)) continue; // a boxed hole: divided by the faces beyond it
            TopoDS_Face ff = TopoDS::Face(build.faces[f].face.Oriented(TopAbs_FORWARD));
            double pf, pl;
            Handle(Geom2d_Curve) pc = BRep_Tool::CurveOnSurface(d.edge, ff, pf, pl);
            if (pc.IsNull()) continue;
            const int K = 48;
            auto scan = [&](const std::vector<double>& lines, bool alongU) {
                auto val = [&](double t) { gp_Pnt2d p = pc->Value(t); return alongU ? p.X() : p.Y(); };
                double prevT = pf, prevV = val(pf);
                for (int k = 1; k <= K; ++k) {
                    double t = pf + (pl - pf) * k / K, cur = val(t);
                    for (double line : lines) {
                        double fa = prevV - line, fb = cur - line;
                        if (std::abs(fb) < 1e-9) { if (k < K) ts.push_back(t); continue; }
                        if (fa * fb >= 0) continue;
                        double a = prevT, b = t;
                        for (int it = 0; it < 48; ++it) {
                            double mid = 0.5 * (a + b), fm = val(mid) - line;
                            if (fa * fm <= 0) b = mid; else { a = mid; fa = fm; }
                        }
                        ts.push_back(0.5 * (a + b));
                    }
                    prevT = t; prevV = cur;
                }
            };
            // On an edge shared with the wall a blend was aligned to, the wall's points are the exact ones, so the
            // blend adds none of its own there.
            bool besideWall = false;
            for (int other : d.faces) {
                const Grid& og = grids[other];
                const bool otherIsBlend = og.feature && (og.feature->kind == Kind::Fillet || og.feature->kind == Kind::Chamfer);
                if (other != f && (og.type == Surf::Cylinder || og.type == Surf::Cone) && !otherIsBlend) besideWall = true;
            }
            if (!(besideWall && g.approximate && g.aligned[0])) scan(g.us, true);
            if (g.useRows && !(besideWall && g.approximate && g.aligned[1])) scan(g.vs, false);
        }
        std::sort(ts.begin(), ts.end());
        d.ts.clear();
        for (double t : ts) if (d.ts.empty() || t - d.ts.back() > 1e-7 * std::max(1.0, t1 - t0)) d.ts.push_back(t);
        d.ts.back() = t1;
        TopoDS_Vertex vf, vl;
        TopExp::Vertices(d.edge, vf, vl);
        gp_Pnt pf = BRep_Tool::Pnt(vf), pl = BRep_Tool::Pnt(vl);
        // A closed curve with no grid lines crossing it still needs a real polygon.
        if (hasCurve && !d.isLine && vf.IsSame(vl) && d.ts.size() < 4) {
            d.ts.clear();
            for (int k = 0; k <= 8; ++k) d.ts.push_back(t0 + (t1 - t0) * k / 8.0);
        }
        // An open curve between grid lines keeps a midpoint where it bends, by half a step of its round faces' count or
        // more (the rule that divides a curve by its turning), or where a face bounded by it and one other edge would
        // collapse. A nearly straight one gets none: the user's Tripod reference has none on a hex pocket's edges along
        // the leg's round end, where every edge had one, splitting the pocket's walls.
        // Not across a blend set to one segment, where that point would be an extra one on its seam.
        bool oneStrip = false;
        for (int f : d.faces) if (grids[f].feature && grids[f].feature->segments >= 0.5 && grids[f].feature->segments < 1.5 && !d.faces.empty() && d.faces.size() == 1) oneStrip = true;
        if (hasCurve && !d.isLine && d.ts.size() == 2 && !oneStrip) {
            auto known = needsMidpoint.find(e - 1);
            if (known == needsMidpoint.end()) known = needsMidpoint.insert({e - 1, curveNeedsMidpoint(d)}).first;
            if (known->second) d.ts.insert(d.ts.begin() + 1, 0.5 * (t0 + t1));
        }
        for (const auto* more : {&refine, &spread}) {
            auto extra = more->find(e - 1);
            if (extra == more->end()) continue;
            d.ts.insert(d.ts.end(), extra->second.begin(), extra->second.end());
            std::sort(d.ts.begin(), d.ts.end());
            d.ts.erase(std::unique(d.ts.begin(), d.ts.end(), [&](double a, double b) { return b - a < 1e-7 * std::max(1.0, t1 - t0); }), d.ts.end());
        }
        // Points closer than kSamePoint are one: the two faces' own even divisions can land some nanometers apart, and each
        // face then kept a different one of the two (tests/parts/fillet_notch_both_sides.anv).
        if (hasCurve && d.ts.size() > 2) {
            BRepAdaptor_Curve c(d.edge);
            std::vector<double> apart{d.ts.front()};
            for (size_t i = 1; i + 1 < d.ts.size(); ++i)
                if (c.Value(d.ts[i]).Distance(c.Value(apart.back())) >= kSamePoint && c.Value(d.ts[i]).Distance(c.Value(d.ts.back())) >= kSamePoint) apart.push_back(d.ts[i]);
            apart.push_back(d.ts.back());
            d.ts = apart;
        }
        d.tiny = !d.degenerate && !vf.IsSame(vl) && standIn(vf).IsSame(standIn(vl)) && staysAtItsEnd(d.edge);
        if (d.tiny) d.ts = {t0, t1};
        d.pts.resize(d.ts.size());
        if (d.degenerate) {
            for (auto& p : d.pts) p = cornerPoint(vf); // where that corner is in the mesh, like every other edge there
        } else {
            BRepAdaptor_Curve c(d.edge);
            for (size_t i = 0; i < d.ts.size(); ++i) d.pts[i] = c.Value(d.ts[i]);
            d.pts.front() = cornerPoint(vf); // shared vertices must be bit-identical across edges
            d.pts.back() = cornerPoint(vl);
        }
    }
}

// A flat face's loops in its plane, the outer one first, each with the material on its left (the outer
// counter-clockwise, holes clockwise), from the edges' current division. Empty if any loop can't be read.
std::vector<Builder::PlaneLoop> Builder::planeLoops(int fi) const {
    std::vector<PlaneLoop> out;
    const TopoDS_Face ff = TopoDS::Face(build.faces[fi].face.Oriented(TopAbs_FORWARD));
    BRepAdaptor_Surface surf(ff, true);
    if (surf.GetType() != GeomAbs_Plane) return out;
    const gp_Pln pln = surf.Plane();
    const TopoDS_Wire outerWire = BRepTools::OuterWire(ff);
    if (outerWire.IsNull()) return out;
    std::vector<TopoDS_Wire> wires{outerWire};
    for (TopExp_Explorer wx(ff, TopAbs_WIRE); wx.More(); wx.Next()) if (!wx.Current().IsSame(outerWire)) wires.push_back(TopoDS::Wire(wx.Current()));
    for (const TopoDS_Wire& w : wires) {
        PlaneLoop L;
        for (BRepTools_WireExplorer we(w, ff); we.More(); we.Next()) {
            const TopoDS_Edge& oe = we.Current();
            const int idx = e2f.FindIndex(oe);
            if (idx <= 0) return {};
            const EdgeData& d = edges[idx - 1];
            if (d.degenerate) continue;
            const int n = (int)d.pts.size();
            const bool rev = oe.Orientation() == TopAbs_REVERSED;
            for (int k = 0; k + 1 < n; ++k) {
                const int i = rev ? n - 1 - k : k, j = rev ? n - 2 - k : k + 1;
                double u, v;
                ElSLib::Parameters(pln, d.pts[i], u, v);
                L.x.push_back(u); L.y.push_back(v);
                L.edge.push_back(idx - 1); L.t0.push_back(d.ts[i]); L.t1.push_back(d.ts[j]);
                L.vertex.push_back(k == 0);
            }
        }
        if (L.x.size() < 3) return {};
        out.push_back(L);
    }
    for (size_t l = 0; l < out.size(); ++l) {
        PlaneLoop& L = out[l];
        const int n = (int)L.x.size();
        double a = 0;
        for (int i = 0; i < n; ++i) a += L.x[i] * L.y[(i + 1) % n] - L.x[(i + 1) % n] * L.y[i];
        if ((l == 0) == (a > 0)) continue;
        // Walk it the other way: point k is old point n - k, and segment k (k to k + 1) is old segment n - k - 1.
        PlaneLoop R = L;
        for (int k = 0; k < n; ++k) {
            const int p = (n - k) % n, s = n - k - 1;
            R.x[k] = L.x[p]; R.y[k] = L.y[p]; R.vertex[k] = L.vertex[p];
            R.edge[k] = L.edge[s]; R.t0[k] = L.t1[s]; R.t1[k] = L.t0[s];
        }
        // A vertex flag marks where an edge starts; walked backwards, a point starts an edge when the old one ended one.
        for (int k = 0; k < n; ++k) R.vertex[k] = R.edge[k] != R.edge[(k + n - 1) % n] || n == 1;
        L = R;
    }
    return out;
}

// The row of wall f through edge e's point at parameter t, when e runs along the wall's straight way (a cylinder's or
// cone's line from rim to rim): a point there is that row crossing it. NaN for any other edge or face.
double Builder::rowAt(int f, int e, double t) const {
    const Grid& g = grids[f];
    const EdgeData& d = edges[e];
    if ((g.type != Surf::Cylinder && g.type != Surf::Cone) || ringOf[f] >= 0 || !d.isLine || d.degenerate) return std::nan("");
    const TopoDS_Face ff = TopoDS::Face(build.faces[f].face.Oriented(TopAbs_FORWARD));
    double a, b;
    Handle(Geom2d_Curve) pc = BRep_Tool::CurveOnSurface(d.edge, ff, a, b);
    if (pc.IsNull()) return std::nan("");
    const gp_Pnt2d p = pc->Value(a), q = pc->Value(b);
    if (std::abs(p.X() - q.X()) > 1e-9 || std::abs(p.Y() - q.Y()) < 1e-12) return std::nan(""); // not along the wall's straight way
    return pc->Value(t).Y();
}

// Whether lines can be carried onto edge e: every face along it must take a point there without changing its shape or
// breaking its grid. A flat face always can. So can a wall the edge runs straight along (a cylinder's or cone's line),
// by a row through the point, which carries the line on round the wall to its other edges; and a wall whose boxed hole
// the edge bounds, since the box's rows follow the hole's count (fitBoxRows). Other curved edges are divided by their
// surfaces' grids, which stay as they are.
bool Builder::freeEdge(int e) const {
    const EdgeData& d = edges[e];
    if (d.degenerate || d.faces.size() != 2) return false;
    for (int f : d.faces) {
        const Grid& g = grids[f];
        if (g.type == Surf::Plane || g.boxedEdges.count(e)) continue;
        const double t = 0.5 * (d.ts.front() + d.ts.back());
        if (!std::isnan(rowAt(f, e, t))) continue;
        return false;
    }
    return true;
}

// The direction, in flat face fi's plane, of a line that arrives at edge e's point t from the face across it: a curved
// face's column (its surface's v way) or row (its u way) through that point, or a flat face's own line ending there
// (lineDir). Only a direction lying in fi's plane counts: a line carries on across an edge only if it can keep its
// direction, so a wall's upright lines run on down a vertical face but end at a floor, which turns away from them.
bool Builder::incomingDir(int fi, int e, double t, const gp_Pln& pln, double& dx, double& dy) const {
    const EdgeData& d = edges[e];
    const gp_Dir n = pln.Axis().Direction(), X = pln.XAxis().Direction(), Y = pln.YAxis().Direction();
    for (int f : d.faces) {
        if (f == fi) continue;
        gp_Vec dir;
        bool found = false;
        const Grid& g = grids[f];
        if (g.type == Surf::Plane) {
            auto it = lineDir.find({e, tKey(t)});
            if (it != lineDir.end()) { dir = gp_Vec(it->second); found = true; }
        } else if (!d.degenerate) {
            const TopoDS_Face ff = TopoDS::Face(build.faces[f].face.Oriented(TopAbs_FORWARD));
            double a, b;
            Handle(Geom2d_Curve) pc = BRep_Tool::CurveOnSurface(d.edge, ff, a, b);
            if (pc.IsNull()) continue;
            const gp_Pnt2d q = pc->Value(t);
            BRepAdaptor_Surface s(ff, true);
            gp_Pnt p; gp_Vec du, dv;
            s.D1(q.X(), q.Y(), p, du, dv);
            const double period = s.IsUPeriodic() ? s.UPeriod() : 0;
            auto onLine = [&](const std::vector<double>& lines, double at, bool periodic) {
                for (double c : lines) {
                    double gap = at - c;
                    if (periodic && period > 0) gap -= period * std::round(gap / period);
                    if (std::abs(gap) < 1e-7) return true;
                }
                return false;
            };
            if (onLine(g.us, q.X(), true)) { dir = dv; found = true; }
            else if (g.useRows && onLine(g.vs, q.Y(), false)) { dir = du; found = true; }
        }
        if (!found || dir.Magnitude() < 1e-12) continue;
        dir.Normalize();
        if (std::abs(dir.Dot(gp_Vec(n))) > 0.05) continue; // turns away from this face
        dx = dir.Dot(gp_Vec(X)); dy = dir.Dot(gp_Vec(Y));
        const double l = std::hypot(dx, dy);
        if (l < 1e-9) continue;
        dx /= l; dy /= l;
        return true;
    }
    return false;
}

// The lines a flat face gets in the simple mode, from its loops in its plane (the outline first, counter-clockwise,
// holes clockwise), which of their points are corners, and the direction of any line arriving at each point:
// - every arriving line carries on straight into the face;
// - where the face has holes, each corner of the outline reaches in along its bisector to a hole it meets (a hex round
//   a hole gets six lines, a square its diagonals);
// - a hole still touched by fewer than two lines gets a straight cut through it, from its two extremes out to the
//   outline, across the way most arriving lines run (or along the outline's longest side), so no polygon goes round it.
// Each line runs until it first meets a loop; lines may cross each other. Lines are along the shape's own ways or at
// deliberate angles, never fitted.
std::vector<Builder::FaceRay> Builder::faceRays(const std::vector<std::vector<std::pair<double, double>>>& pts, const std::vector<std::vector<char>>& corner,
                                                const std::vector<std::vector<std::array<double, 2>>>& incoming, const std::vector<std::vector<int>>* incomingMirror,
                                                const std::vector<MirrorRay>* cutRays) const {
    std::vector<FaceRay> rays;
    // From (x, y) on loop l0 (point i0, or on segment s0 when i0 < 0) along (dx, dy) to the first loop it meets.
    auto castFrom = [&](double x, double y, int l0, int i0, int s0, double dx, double dy, FaceRay& r) {
        double best = 1e300;
        r = {l0, i0, -1, -1, 0, dx, dy};
        for (int l = 0; l < (int)pts.size(); ++l) {
            const int n = (int)pts[l].size();
            for (int s = 0; s < n; ++s) {
                if (l == l0 && (i0 >= 0 ? (s == i0 || (s + 1) % n == i0) : s == s0)) continue;
                const double x0 = pts[l][s].first, y0 = pts[l][s].second, ex = pts[l][(s + 1) % n].first - x0, ey = pts[l][(s + 1) % n].second - y0;
                const double den = cross2(dx, dy, ex, ey);
                if (std::abs(den) < 1e-300) continue;
                const double rx = x0 - x, ry = y0 - y, along = cross2(rx, ry, ex, ey) / den, w = cross2(rx, ry, dx, dy) / den;
                // A hair past an end counts: a line through a point, or along an edge, could slip between its two segments.
                if (along > 1e-12 && w >= -1e-9 && w <= 1 + 1e-9 && along < best) { best = along; r.toLoop = l; r.toSegment = s; r.w = std::clamp(w, 0.0, 1.0); }
            }
        }
        return r.toLoop >= 0;
    };
    auto cast = [&](int l0, int i0, double dx, double dy, FaceRay& r) { return castFrom(pts[l0][i0].first, pts[l0][i0].second, l0, i0, -1, dx, dy, r); };
    auto inward = [&](int l, int i, double& nx, double& ny) { // the left of the loop's way at point i: into the material
        const int n = (int)pts[l].size();
        const auto& p = pts[l][(i + n - 1) % n]; const auto& q = pts[l][(i + 1) % n];
        const double tx = q.first - p.first, ty = q.second - p.second, lt = std::hypot(tx, ty);
        nx = lt > 0 ? -ty / lt : 0; ny = lt > 0 ? tx / lt : 0;
    };
    std::vector<int> touched(pts.size(), 0);
    double cx = 0, cy = 0; int carried = 0; // the way most arriving lines run (as an undirected axis)
    for (int l = 0; l < (int)pts.size(); ++l)
        for (int i = 0; i < (int)pts[l].size(); ++i) {
            double dx = incoming[l][i][0], dy = incoming[l][i][1];
            if (std::isnan(dx)) continue;
            double nx, ny;
            inward(l, i, nx, ny);
            if (dx * nx + dy * ny < 0) { dx = -dx; dy = -dy; }
            // Only a line crossing the edge nearly square carries on: a circle's row met at a slant would run on at an
            // odd angle, which reads as noise rather than a choice.
            if (dx * nx + dy * ny < std::cos(30 * kPi / 180)) continue;
            FaceRay r;
            if (!cast(l, i, dx, dy, r)) continue;
            if (incomingMirror) r.mirror = (*incomingMirror)[l][i]; // a symmetry line carrying on across this face
            rays.push_back(r);
        }
    // A flat ring between two circles round one centre (a counterbore's floor, the flat between a chamfered hole and a
    // dome): each point of the outer circle facing a point of the inner one, at the same angle from the centre (within a
    // hundredth of a step), is joined to it straight, as a modeller carries the round walls' columns across the ring. The
    // walls' columns stand at their features' fixed angles, so equal counts give a ring of quads (the user's Tripod
    // reference); where points don't face each other the ring keeps n-gons. Those walls' columns run square to the face,
    // so no line arrives to carry on, and the ring used to get a cut instead, two n-gons round the hole.
    if (pts.size() == 2) {
        double ox, oy, orad, ix, iy, irad;
        if (roundLoop(pts[0], ox, oy, orad) && roundLoop(pts[1], ix, iy, irad) && std::hypot(ox - ix, oy - iy) <= 1e-6 * orad) {
            const int n0 = (int)pts[0].size(), n1 = (int)pts[1].size();
            const double same = 0.01 * 2 * kPi / std::max(n0, n1);
            for (int i = 0; i < n0; ++i) {
                const double a = std::atan2(pts[0][i].second - oy, pts[0][i].first - ox);
                for (int j = 0; j < n1; ++j) {
                    if (std::abs(std::remainder(a - std::atan2(pts[1][j].second - oy, pts[1][j].first - ox), 2 * kPi)) > same) continue;
                    const double dx = pts[1][j].first - pts[0][i].first, dy = pts[1][j].second - pts[0][i].second, l = std::hypot(dx, dy);
                    if (l > 0) rays.push_back({0, i, 1, j, 0, dx / l, dy / l}); // ends exactly on that point
                    break;
                }
            }
        }
    }
    const size_t arrived = rays.size(); // rays [0, arrived) carry lines on; the strips follow
    // Strips: a point on a straight side whose square line across the face lands on a point of a parallel straight side
    // (within a fifth of a step there) is joined to it, as a strip of faces between two facing sides is drawn by hand
    // (a prong's top). Nothing is made up: without a facing point, no line. Between curves there are none: a round tip's
    // square lines all meet at its centre, in a star of slivers, and lines between a leg's curved sides run at whatever
    // angle the curves give (the user's Tripod bottom, which the reference leaves as plain n-gons).
    auto straightRun = [&](int l, int i, double& tx, double& ty) { // the point's two segments run on in one direction
        const int n = (int)pts[l].size();
        const auto& p = pts[l][(i + n - 1) % n]; const auto& c = pts[l][i]; const auto& q = pts[l][(i + 1) % n];
        const double ax = c.first - p.first, ay = c.second - p.second, bx = q.first - c.first, by = q.second - c.second;
        const double la = std::hypot(ax, ay), lb = std::hypot(bx, by);
        if (la <= 0 || lb <= 0 || ax * bx + ay * by <= 0) return false;
        tx = ax / la; ty = ay / la;
        return std::abs(cross2(ax, ay, bx, by)) / (la * lb) < std::sin(kPi / 180);
    };
    using Pt = std::pair<int, int>; // loop, point
    std::set<std::pair<Pt, Pt>> joined; // each pair once: the far point's own square line comes back here
    for (int l = 0; l < (int)pts.size(); ++l)
        for (int i = 0; i < (int)pts[l].size(); ++i) {
            double tx, ty;
            if (corner[l][i] || !straightRun(l, i, tx, ty)) continue;
            double nx, ny;
            inward(l, i, nx, ny);
            FaceRay r;
            if (!cast(l, i, nx, ny, r)) continue;
            const int m = (int)pts[r.toLoop].size();
            if (std::min(r.w, 1 - r.w) > 0.2) continue; // no point there to meet
            const int land = r.w < 0.5 ? r.toSegment : (r.toSegment + 1) % m;
            double sx, sy;
            if (!straightRun(r.toLoop, land, sx, sy) || std::abs(cross2(tx, ty, sx, sy)) > std::sin(2 * kPi / 180)) continue;
            const Pt from{l, i}, to{r.toLoop, land};
            if (from == to || !joined.insert({std::min(from, to), std::max(from, to)}).second) continue;
            r.w = r.w < 0.5 ? 0 : 1; // ends exactly on that point
            rays.push_back(r);
        }
    // Lines may cross only square, as a grid's do. Lines that would cross at any other angle converge, like a fillet's
    // columns carried into the disc it rims, which all met at the centre in a fan, their crossings a hair apart (open
    // edges on a random part): both are left out, and the face stays an n-gon there.
    {
        auto endOf = [&](const FaceRay& r) {
            const int m = (int)pts[r.toLoop].size();
            const auto& a = pts[r.toLoop][r.toSegment]; const auto& b = pts[r.toLoop][(r.toSegment + 1) % m];
            return std::make_pair(a.first + r.w * (b.first - a.first), a.second + r.w * (b.second - a.second));
        };
        std::vector<char> drop(rays.size(), 0);
        for (size_t i = 0; i < rays.size(); ++i)
            for (size_t j = i + 1; j < rays.size(); ++j) {
                const FaceRay& r = rays[i]; const FaceRay& s = rays[j];
                if (std::abs(r.dx * s.dx + r.dy * s.dy) < std::sin(2 * kPi / 180)) continue; // square: a grid
                const auto& A = pts[r.fromLoop][r.fromPoint]; const auto B = endOf(r);
                const auto& C = pts[s.fromLoop][s.fromPoint]; const auto D = endOf(s);
                const double d1 = cross2(B.first - A.first, B.second - A.second, C.first - A.first, C.second - A.second);
                const double d2 = cross2(B.first - A.first, B.second - A.second, D.first - A.first, D.second - A.second);
                const double d3 = cross2(D.first - C.first, D.second - C.second, A.first - C.first, A.second - C.second);
                const double d4 = cross2(D.first - C.first, D.second - C.second, B.first - C.first, B.second - C.second);
                if (d1 * d2 < 0 && d3 * d4 < 0) drop[i] = drop[j] = 1;
            }
        std::vector<FaceRay> kept;
        for (size_t i = 0; i < rays.size(); ++i) {
            if (drop[i]) continue;
            kept.push_back(rays[i]);
            if (i >= arrived) continue;
            touched[rays[i].fromLoop]++; touched[rays[i].toLoop]++;
            const double ang = 2 * std::atan2(rays[i].dy, rays[i].dx); // doubled, so opposite ways add up
            cx += std::cos(ang); cy += std::sin(ang); ++carried;
        }
        rays = kept;
    }
    // Corners reach for a hole only round one hole centred in a convex outline (a nut's hex, a square plate), where the
    // lines are the shape's own symmetry; elsewhere they'd run at whatever angle the corners happen to make.
    bool centred = pts.size() == 2;
    if (centred) {
        const int n = (int)pts[0].size();
        double ox = 0, oy = 0, hx = 0, hy = 0, x0 = 1e300, x1 = -1e300, y0 = 1e300, y1 = -1e300;
        for (int i = 0; i < n && centred; ++i) {
            const auto& p = pts[0][(i + n - 1) % n]; const auto& c = pts[0][i]; const auto& q = pts[0][(i + 1) % n];
            if (cross2(c.first - p.first, c.second - p.second, q.first - c.first, q.second - c.second) < -1e-12) centred = false; // a reflex point
            ox += c.first; oy += c.second;
            x0 = std::min(x0, c.first); x1 = std::max(x1, c.first); y0 = std::min(y0, c.second); y1 = std::max(y1, c.second);
        }
        for (const auto& p : pts[1]) { hx += p.first; hy += p.second; }
        ox /= n; oy /= n; hx /= pts[1].size(); hy /= pts[1].size();
        if (std::hypot(ox - hx, oy - hy) > 0.15 * std::max(x1 - x0, y1 - y0)) centred = false;
    }
    if (centred) {
        // They're the symmetry only when they come from all round the hole: at least three, each to its own point of it.
        // Two from one side, both to the hole's nearest point, made a polygon passing that point twice, and the face fell
        // back to triangles (the Tripod's slot wall, once a nearly straight top edge lost its midpoint and turned convex).
        const int n = (int)pts[0].size();
        std::vector<FaceRay> reach;
        std::set<int> landed;
        for (int i = 0; i < n; ++i) {
            if (!corner[0][i]) continue;
            const auto& p = pts[0][(i + n - 1) % n]; const auto& c = pts[0][i]; const auto& q = pts[0][(i + 1) % n];
            double ax = p.first - c.first, ay = p.second - c.second, bx = q.first - c.first, by = q.second - c.second;
            const double la = std::hypot(ax, ay), lb = std::hypot(bx, by);
            if (la <= 0 || lb <= 0 || cross2(bx, by, ax, ay) <= 0) continue; // a reflex corner has no inward bisector
            double dx = ax / la + bx / lb, dy = ay / la + by / lb;
            const double ld = std::hypot(dx, dy);
            if (ld < 1e-12) continue;
            FaceRay r;
            if (!cast(0, i, dx / ld, dy / ld, r) || r.toLoop <= 0) continue;
            const int m = (int)pts[r.toLoop].size();
            landed.insert(r.w < 0.5 ? r.toSegment : (r.toSegment + 1) % m); // the point it ends on (meshFace)
            reach.push_back(r);
        }
        if (reach.size() >= 3 && landed.size() == reach.size())
            for (const FaceRay& r : reach) { rays.push_back(r); touched[0]++; touched[r.toLoop]++; }
    }
    // The cut's way: across most arriving lines, else along the outline's longest side.
    double axx = 1, axy = 0;
    if (carried > 0 && std::hypot(cx, cy) > 1e-9) { const double a = 0.5 * std::atan2(cy, cx) + kPi / 2; axx = std::cos(a); axy = std::sin(a); }
    else {
        double longest = 0;
        const int n = (int)pts[0].size();
        for (int i = 0; i < n; ++i) {
            const double ex = pts[0][(i + 1) % n].first - pts[0][i].first, ey = pts[0][(i + 1) % n].second - pts[0][i].second, l = std::hypot(ex, ey);
            if (l > longest) { longest = l; axx = ex / l; axy = ey / l; }
        }
    }
    for (int h = 1; h < (int)pts.size(); ++h) {
        if (touched[h] >= 2) continue;
        // Along the face's own mirror axes when it has some (findMirrors): from where each leaves the hole out to the
        // outline. Where an axis leaves the hole between two of its points, the line starts on that segment, and
        // featureLines puts a point there.
        if (h == 1 && pts.size() == 2 && cutRays && !cutRays->empty()) {
            const int m = (int)pts[1].size();
            for (const MirrorRay& mr : *cutRays) {
                int seg = -1;
                double w = 0, best = 1e300;
                for (int s = 0; s < m; ++s) {
                    const double x0 = pts[1][s].first, y0 = pts[1][s].second, ex = pts[1][(s + 1) % m].first - x0, ey = pts[1][(s + 1) % m].second - y0;
                    const double den = cross2(mr.dx, mr.dy, ex, ey);
                    if (std::abs(den) < 1e-300) continue;
                    const double rx = x0 - mr.x, ry = y0 - mr.y, along = cross2(rx, ry, ex, ey) / den, ww = cross2(rx, ry, mr.dx, mr.dy) / den;
                    if (along > 0 && ww >= -1e-9 && ww <= 1 + 1e-9 && along < best) { best = along; seg = s; w = std::clamp(ww, 0.0, 1.0); }
                }
                if (seg < 0) continue;
                const bool atPoint = w < 1e-6 || w > 1 - 1e-6;
                const int from = w < 0.5 ? seg : (seg + 1) % m;
                FaceRay r;
                const double hx = pts[1][seg].first + w * (pts[1][(seg + 1) % m].first - pts[1][seg].first), hy = pts[1][seg].second + w * (pts[1][(seg + 1) % m].second - pts[1][seg].second);
                if (!(atPoint ? cast(1, from, mr.dx, mr.dy, r) : castFrom(hx, hy, 1, -1, seg, mr.dx, mr.dy, r)) || r.toLoop != 0) continue;
                if (!atPoint) { r.fromSegment = seg; r.fromW = w; }
                r.fromPoint = from;
                r.mirror = mr.mirror;
                rays.push_back(r);
            }
            continue;
        }
        int lo = 0, hi = 0;
        for (int i = 0; i < (int)pts[h].size(); ++i) {
            const double s = pts[h][i].first * axx + pts[h][i].second * axy;
            if (s < pts[h][lo].first * axx + pts[h][lo].second * axy) lo = i;
            if (s > pts[h][hi].first * axx + pts[h][hi].second * axy) hi = i;
        }
        FaceRay r;
        if (cast(h, hi, axx, axy, r)) rays.push_back(r);
        if (cast(h, lo, -axx, -axy, r)) rays.push_back(r);
    }
    return rays;
}

// Simple mode: carries flat faces' lines (faceRays) onto their edges, a point where each lands, so the face across can
// carry it on in turn if it keeps its way there. An edge that can't take a point (a curve another surface divides)
// keeps its points, and the line ends on the nearest of them (meshFace). Returns whether any point was added.
bool Builder::featureLines() {
    bool grew = false;
    for (size_t fi = 0; fi < build.faces.size(); ++fi) {
        if (grids[fi].type != Surf::Plane || ringOf[fi] >= 0) continue;
        const std::vector<PlaneLoop> loops = planeLoops((int)fi);
        if (loops.empty()) {
            // A sliver whose outline has under three points (two straight edges, as a flawed cut can leave) gets one in
            // the middle of its longest edge, so it can still be meshed rather than left open.
            const TopoDS_Face ff = TopoDS::Face(build.faces[fi].face.Oriented(TopAbs_FORWARD));
            int longest = -1; double best = -1, points = 0;
            for (TopExp_Explorer ex(ff, TopAbs_EDGE); ex.More(); ex.Next()) {
                const int e = e2f.FindIndex(ex.Current()) - 1;
                if (e < 0 || edges[e].degenerate) continue;
                points += (double)edges[e].ts.size() - 1;
                double t0, t1;
                BRep_Tool::Range(edges[e].edge, t0, t1);
                const double len = edges[e].pts.front().Distance(edges[e].pts.back()) + std::abs(t1 - t0) * 1e-12;
                if (len > best) { best = len; longest = e; }
            }
            if (longest >= 0 && points < 3) {
                double t0, t1;
                BRep_Tool::Range(edges[longest].edge, t0, t1);
                if (spread[longest].insert(0.5 * (t0 + t1)).second) grew = true;
            }
            continue;
        }
        const gp_Pln pln = BRepAdaptor_Surface(TopoDS::Face(build.faces[fi].face.Oriented(TopAbs_FORWARD)), true).Plane();
        std::vector<std::vector<std::pair<double, double>>> pts(loops.size());
        std::vector<std::vector<char>> corner(loops.size());
        std::vector<std::vector<std::array<double, 2>>> incoming(loops.size());
        std::vector<std::vector<int>> inMirror(loops.size());
        for (size_t l = 0; l < loops.size(); ++l) {
            const PlaneLoop& L = loops[l];
            const int n = (int)L.x.size();
            for (int i = 0; i < n; ++i) {
                pts[l].push_back({L.x[i], L.y[i]});
                const int p = (i + n - 1) % n, q = (i + 1) % n;
                const double ax = L.x[i] - L.x[p], ay = L.y[i] - L.y[p], bx = L.x[q] - L.x[i], by = L.y[q] - L.y[i];
                corner[l].push_back(L.vertex[i] && std::abs(std::atan2(cross2(ax, ay, bx, by), ax * bx + ay * by)) > 30 * kPi / 180);
                double dx = std::nan(""), dy = std::nan("");
                if (!L.vertex[i] && !incomingDir((int)fi, L.edge[i], L.t0[i], pln, dx, dy)) dx = dy = std::nan("");
                levelArriving((int)fi, pln, ElSLib::Value(L.x[i], L.y[i], pln), 1, 1, dx, dy);
                const int k = mirrorArriving((int)fi, pln, ElSLib::Value(L.x[i], L.y[i], pln), 1, 1, dx, dy);
                incoming[l].push_back({dx, dy});
                inMirror[l].push_back(k);
            }
        }
        const std::vector<MirrorRay> cut = mirrorRaysIn((int)fi, pln, 1, 1);
        // A symmetry line's points go on any edge, curved too, exactly where its plane crosses it, and are marked so the
        // line carries on across a face symmetric about the same plane. A ring's rim keeps its own points.
        auto mirrorPoint = [&](const PlaneLoop& L, int seg, double w, int k) {
            const int e = L.edge[seg];
            if (ringEdgeTs.count(e)) return;
            const EdgeData& d = edges[e];
            BRepAdaptor_Curve cv(d.edge);
            const Mirror& mr = mirrors[k];
            auto side = [&](double t) { return gp_Vec(mr.c, cv.Value(t)).Dot(gp_Vec(mr.m)); };
            double a = L.t0[seg], b = L.t1[seg], fa = side(a), fb = side(b), t = a + w * (b - a);
            if (std::abs(fa) < 1e-9) t = a;
            else if (std::abs(fb) < 1e-9) t = b;
            else if (fa * fb < 0) {
                for (int it = 0; it < 60; ++it) { const double mid = 0.5 * (a + b), fm = side(mid); if (fa * fm <= 0) b = mid; else { a = mid; fa = fm; } }
                t = 0.5 * (a + b);
            }
            bool have = false;
            for (double s : d.ts) if (std::abs(s - t) < 1e-9 * std::max(1.0, std::abs(d.ts.back() - d.ts.front()))) { have = true; t = s; }
            if (!have && spread[e].insert(t).second) grew = true;
            const gp_Pnt at = cv.Value(t);
            if (mirrorAtPoint(at) < 0) mirrorPoints.push_back({at, k});
        };
        for (const FaceRay& r : faceRays(pts, corner, incoming, &inMirror, &cut)) {
            if (r.mirror >= 0) {
                if (r.fromSegment >= 0) mirrorPoint(loops[r.fromLoop], r.fromSegment, r.fromW, r.mirror);
                mirrorPoint(loops[r.toLoop], r.toSegment, r.w, r.mirror);
                continue;
            }
            const PlaneLoop& L = loops[r.toLoop];
            const int e = L.edge[r.toSegment];
            if (!freeEdge(e)) continue; // it ends on the nearest point already there
            const double t = L.t0[r.toSegment] + r.w * (L.t1[r.toSegment] - L.t0[r.toSegment]);
            const EdgeData& d = edges[e];
            bool have = false;
            for (double s : d.ts) if (std::abs(s - t) < 1e-9 * std::max(1.0, std::abs(d.ts.back() - d.ts.front()))) have = true;
            if (have) continue;
            // The line's way in 3D, kept for the face across.
            const gp_Vec dir = gp_Vec(pln.XAxis().Direction()) * r.dx + gp_Vec(pln.YAxis().Direction()) * r.dy;
            if (std::getenv("ANVIL_LINES")) {
                const gp_Pnt at = BRepAdaptor_Curve(d.edge).Value(t);
                std::printf("line on %s from loop %d point %d (%.3f %.3f) to loop %d: point at (%.3f %.3f %.3f)\n", build.faces[fi].id.c_str(), r.fromLoop, r.fromPoint,
                            pts[r.fromLoop][r.fromPoint].first, pts[r.fromLoop][r.fromPoint].second, r.toLoop, at.X(), at.Y(), at.Z());
            }
            bool rowed = false;
            for (int f : d.faces) if (!std::isnan(rowAt(f, e, t))) rowed = true;
            if (rowed) { if (putPoint(e, t)) grew = true; continue; } // a row of the wall gives the point
            if (spread[e].insert(t).second) grew = true;
            lineDir[{e, tKey(t)}] = gp_Dir(dir);
        }
    }
    return grew;
}

// Simple mode: a row on a round side wall of an extrusion runs round all its side walls, as an edge loop (the user's
// Tripod reference: the bolt's height, a row the slot wall's cut through the bolt hole puts on the leg's round end, runs
// along the leg's flat sides and round the hub between the legs, through the counterbore's and the hex pocket's side
// corners; it used to stop where they cut the round end). Round side walls whose axis is the extrusion's way take the
// row; flat side walls along it get a level line across (levelArriving, faceRays), from where the row meets their edges.
// Rows are gathered each round, since lines carried onto walls add some. Returns whether anything was added.
bool Builder::levelRows() {
    bool grew = false;
    auto sideWall = [&](size_t f) { return grids[f].feature && grids[f].feature->kind == Kind::Extrude && build.faces[f].root.find("/side/") != std::string::npos && ringOf[f] < 0; };
    struct Level { const Feature* feature; gp_Pnt p; gp_Dir n; };
    std::vector<Level> levels;
    for (size_t f = 0; f < build.faces.size(); ++f) {
        const Grid& g = grids[f];
        if (!sideWall(f) || g.type != Surf::Cylinder || !g.useRows) continue;
        const gp_Ax1 axis = BRepAdaptor_Surface(build.faces[f].face, true).Cylinder().Axis();
        for (double v : g.vs) {
            const gp_Pnt p = axis.Location().Translated(gp_Vec(axis.Direction()) * v);
            bool have = false;
            for (const Level& l : levels) if (l.feature == g.feature && std::abs(l.n.Dot(axis.Direction())) > 1 - 1e-9 && std::abs(gp_Vec(l.p, p).Dot(gp_Vec(l.n))) < 1e-9) have = true;
            if (!have) levels.push_back({g.feature, p, axis.Direction()});
        }
    }
    for (const Level& lv : levels)
        for (size_t f = 0; f < build.faces.size(); ++f) {
            Grid& g = grids[f];
            if (!sideWall(f) || g.feature != lv.feature) continue;
            const TopoDS_Face ff = TopoDS::Face(build.faces[f].face.Oriented(TopAbs_FORWARD));
            BRepAdaptor_Surface s(ff, true);
            if (g.type == Surf::Cylinder) {
                const gp_Ax1 axis = s.Cylinder().Axis();
                if (std::abs(axis.Direction().Dot(lv.n)) < 1 - 1e-9) continue;
                double u0, u1, v0, v1;
                BRepTools::UVBounds(ff, u0, u1, v0, v1);
                const double v = gp_Vec(axis.Location(), lv.p).Dot(gp_Vec(axis.Direction()));
                if (v <= v0 + 1e-9 || v >= v1 - 1e-9) continue;
                if (std::find_if(g.vs.begin(), g.vs.end(), [&](double r) { return std::abs(r - v) < 1e-9; }) != g.vs.end()) continue;
                g.vs.push_back(v);
                std::sort(g.vs.begin(), g.vs.end());
                g.useRows = true;
                grew = true;
            } else if (g.type == Surf::Other && s.GetType() == GeomAbs_SurfaceOfExtrusion) {
                // A side swept from a curve (a leg's curved side): v runs along the extrusion from the curve, so the level
                // is one v when the curve lies square to the way (its points all at one height along it).
                const gp_Dir way = s.Direction();
                if (std::abs(way.Dot(lv.n)) < 1 - 1e-9) continue;
                double u0, u1, v0, v1;
                BRepTools::UVBounds(ff, u0, u1, v0, v1);
                const double h0 = gp_Vec(s.Value(u0, v0).XYZ()).Dot(gp_Vec(way)), h1 = gp_Vec(s.Value(u1, v0).XYZ()).Dot(gp_Vec(way)), hm = gp_Vec(s.Value(0.5 * (u0 + u1), v0).XYZ()).Dot(gp_Vec(way));
                if (std::abs(h0 - h1) > 1e-9 || std::abs(h0 - hm) > 1e-9) continue;
                const double v = v0 + gp_Vec(s.Value(u0, v0), lv.p).Dot(gp_Vec(way));
                if (v <= v0 + 1e-9 || v >= v1 - 1e-9) continue;
                if (std::find_if(g.vs.begin(), g.vs.end(), [&](double r) { return std::abs(r - v) < 1e-9; }) != g.vs.end()) continue;
                g.vs.push_back(v);
                std::sort(g.vs.begin(), g.vs.end());
                g.useRows = true;
                grew = true;
            } else if (g.type == Surf::Plane) {
                if (std::abs(s.Plane().Axis().Direction().Dot(lv.n)) > 1e-9) continue;
                auto& mine = levelOf[(int)f];
                bool have = false;
                for (const auto& [q, n] : mine) if (std::abs(gp_Vec(q, lv.p).Dot(gp_Vec(n))) < 1e-9) have = true;
                if (!have) { mine.push_back({lv.p, lv.n}); grew = true; }
            }
        }
    return grew;
}

// A flat side wall's point on one of its levels (levelRows): the level line's way in its plane, scaled by su, sv.
bool Builder::levelArriving(int fi, const gp_Pln& pln, const gp_Pnt& p, double su, double sv, double& dx, double& dy) const {
    auto it = levelOf.find(fi);
    if (it == levelOf.end()) return false;
    for (const auto& [q, n] : it->second) {
        if (std::abs(gp_Vec(q, p).Dot(gp_Vec(n))) > 1e-7) continue;
        const gp_Vec d = gp_Vec(n).Crossed(gp_Vec(pln.Axis().Direction()));
        const double x = d.Dot(gp_Vec(pln.XAxis().Direction())) * su, y = d.Dot(gp_Vec(pln.YAxis().Direction())) * sv, l = std::hypot(x, y);
        if (l < 1e-12) return false;
        dx = x / l; dy = y / l;
        return true;
    }
    return false;
}

// Simple mode: a hole in a cylinder or cone wall gets a row through its middle, so no polygon goes round it; the wall's
// columns end on it and the cells beside it are n-gons. Nothing is boxed or fitted.
void Builder::holeRows() {
    for (size_t fi = 0; fi < build.faces.size(); ++fi) {
        Grid& g = grids[fi];
        if ((g.type != Surf::Cylinder && g.type != Surf::Cone) || ringOf[fi] >= 0) continue;
        const TopoDS_Face ff = TopoDS::Face(build.faces[fi].face.Oriented(TopAbs_FORWARD));
        double fu0, fu1, fv0, fv1;
        BRepTools::UVBounds(ff, fu0, fu1, fv0, fv1);
        const TopoDS_Wire outerWire = BRepTools::OuterWire(ff);
        for (TopExp_Explorer wx(ff, TopAbs_WIRE); wx.More(); wx.Next()) {
            if (wx.Current().IsSame(outerWire)) continue;
            double v0 = 1e300, v1 = -1e300;
            for (TopExp_Explorer ex(wx.Current(), TopAbs_EDGE); ex.More(); ex.Next()) {
                double a, b;
                Handle(Geom2d_Curve) pc = BRep_Tool::CurveOnSurface(TopoDS::Edge(ex.Current()), ff, a, b);
                if (pc.IsNull()) continue;
                for (int k = 0; k <= 24; ++k) { const double v = pc->Value(a + (b - a) * k / 24.0).Y(); v0 = std::min(v0, v); v1 = std::max(v1, v); }
            }
            if (v0 > v1) continue;
            const double mid = 0.5 * (v0 + v1);
            if (mid <= fv0 || mid >= fv1) continue;
            bool have = false;
            for (double r : g.vs) if (r > v0 && r < v1) have = true; // a row already crosses it
            if (have) continue;
            g.vs.push_back(mid);
            std::sort(g.vs.begin(), g.vs.end());
            g.useRows = true;
        }
    }
}

// Puts a point on edge e at parameter t (freeEdge): as a row on each wall the edge runs along, which gives the point
// where it crosses, else directly. A row closer than a quarter of a column to one already there is that one instead,
// moving the point a little rather than crowding the wall. Returns whether anything was added.
// A straight edge between two flat faces: nothing else divides it, so it holds just a count (evenCount), its points
// evenly spaced. Points placed where rays or neighbours happened to put them clustered into sliver rows and quads of
// very different sizes side by side (the user's Tripod); counts keep the structure and even spacing keeps the sizes.
bool Builder::evenEdge(int e) const {
    const EdgeData& d = edges[e];
    if (!d.isLine || d.degenerate || d.faces.size() != 2) return false;
    for (int f : d.faces) if (grids[f].type != Surf::Plane) return false;
    return true;
}

int Builder::segmentsOf(int e) const {
    auto it = evenCount.find(e);
    return it != evenCount.end() ? it->second : std::max(1, (int)edges[e].ts.size() - 1);
}

// At least n segments on an even edge, evenly spaced. Returns whether that changed anything.
bool Builder::raiseCount(int e, int n) {
    int& count = evenCount[e];
    if (count < 1) count = 1;
    if (n <= count) return false;
    count = n;
    const EdgeData& d = edges[e];
    double t0, t1;
    BRep_Tool::Range(d.edge, t0, t1);
    std::set<double>& at = spread[e];
    at.clear();
    for (int k = 1; k < n; ++k) at.insert(t0 + (t1 - t0) * k / n);
    return true;
}

bool Builder::putPoint(int e, double t) {
    const EdgeData& d = edges[e];
    if (evenEdge(e)) return raiseCount(e, segmentsOf(e) + 1); // one more segment, all of them re-spaced
    for (double have : d.ts) if (std::abs(have - t) < 1e-9 * std::max(1.0, std::abs(d.ts.back() - d.ts.front()))) return false;
    // A point closer to one already on the edge than a fifth of their segment would only make a sliver row, a hair from
    // the line already there: it's left out, and the faces absorb the difference with a transition instead.
    for (size_t k = 0; k + 1 < d.ts.size(); ++k) {
        const double lo = std::min(d.ts[k], d.ts[k + 1]), hi = std::max(d.ts[k], d.ts[k + 1]);
        if (t < lo || t > hi) continue;
        if (std::min(t - lo, hi - t) < 0.2 * (hi - lo)) return false;
        break;
    }
    bool rowed = false, grew = false;
    for (int f : d.faces) {
        const double v = rowAt(f, e, t);
        if (std::isnan(v)) continue;
        rowed = true;
        Grid& g = grids[f];
        const double near = 0.25 * (2 * kPi / std::max(3, g.sides)) * g.su;
        bool have = false;
        for (double r : g.vs) if (std::abs(r - v) < near) have = true;
        if (have) continue;
        g.vs.push_back(v);
        std::sort(g.vs.begin(), g.vs.end());
        g.useRows = true;
        grew = true;
    }
    if (!rowed && spread[e].insert(t).second) grew = true;
    return grew;
}

// Continuity across flat faces: the lines a face's neighbours bring to it carry on across it, the way a modeller would
// draw them, by putting points on its straight edges, which its other neighbours then carry on in turn.
// - A face with one hole: each hole point casts a ray outward, square to the hole, to the outline. The outline's
//   corners, then its other points, each take the nearest ray; the rays left over add points to its straight edges
//   between flat faces. Then hole and outline have the same count, and meshFace joins them with one quad per side,
//   corners included (the diagonals from a circle to a square's corners).
// - A face with four corners and no hole: opposite sides get the same count, the side with fewer points taking new
//   ones where the other side's lie, so meshFace can fill it with a straight grid.
// Counts only grow, so repeating this ends. Returns whether any point was added.
bool Builder::spreadLines() {
    bool grew = false;
    auto add = [&](int e, double t) { if (putPoint(e, t)) grew = true; };
    for (size_t fi = 0; fi < build.faces.size(); ++fi) {
        if (grids[fi].type != Surf::Plane || ringOf[fi] >= 0) continue;
        const std::vector<PlaneLoop> loops = planeLoops((int)fi);
        if (loops.empty()) continue;
        const PlaneLoop& O = loops[0];
        const int no = (int)O.x.size();
        std::vector<double> segLen(no), cum(no + 1, 0);
        for (int i = 0; i < no; ++i) { segLen[i] = std::hypot(O.x[(i + 1) % no] - O.x[i], O.y[(i + 1) % no] - O.y[i]); cum[i + 1] = cum[i] + segLen[i]; }
        const double perimeter = cum[no];
        if (perimeter <= 0) continue;
        auto turnAt = [&](const PlaneLoop& L, int i) {
            const int n = (int)L.x.size();
            const int p = (i + n - 1) % n, q = (i + 1) % n;
            const double ax = L.x[i] - L.x[p], ay = L.y[i] - L.y[p], bx = L.x[q] - L.x[i], by = L.y[q] - L.y[i];
            return std::atan2(cross2(ax, ay, bx, by), ax * bx + ay * by);
        };
        const double cornerTurn = 30 * kPi / 180; // where two edges meet at more than this, it's a corner of the face
        std::vector<int> corners;
        for (int i = 0; i < no; ++i) if (O.vertex[i] && std::abs(turnAt(O, i)) > cornerTurn) corners.push_back(i);
        // The point a fraction w along segment s of the outline, put on its edge if that edge can take it.
        auto addOnSegment = [&](int s, double w) {
            if (!freeEdge(O.edge[s])) return false;
            add(O.edge[s], O.t0[s] + w * (O.t1[s] - O.t0[s]));
            return true;
        };
        if (loops.size() >= 2) {
            // Holes: one cell each (holeCells), each hole's rays across its own cell (cellRays). Where a cut between
            // two cells meets the outline gets a point, and so does every ray no corner took that lands on the outline.
            std::vector<std::pair<double, double>> outerPts;
            for (int i = 0; i < no; ++i) outerPts.push_back({O.x[i], O.y[i]});
            std::vector<std::vector<std::pair<double, double>>> holePts(loops.size() - 1);
            for (size_t l = 1; l < loops.size(); ++l) for (size_t i = 0; i < loops[l].x.size(); ++i) holePts[l - 1].push_back({loops[l].x[i], loops[l].y[i]});
            std::vector<HoleCell> cells;
            if (!holeCells(outerPts, holePts, cells)) continue;
            for (size_t c = 0; c < cells.size(); ++c) {
                const HoleCell& cell = cells[c];
                const int nc = (int)cell.corners.size();
                // Where a cut meets the outline: a point there, except on an even edge, whose nearest point the cut
                // then ends on (holeCellRings).
                for (const CellCorner& k : cell.corners) if (k.seg >= 0 && k.w > 1e-9 && k.w < 1 - 1e-9 && !evenEdge(O.edge[k.seg])) addOnSegment(k.seg, k.w);
                std::vector<CellRay> rays;
                if (!cellRays(holePts[c], cell, rays)) continue;
                std::map<int, int> more; // per even edge, the rays no point took: that many more segments, evenly spaced
                for (const CellRay& r : rays) {
                    if (r.corner >= 0 || cell.cut[r.side] >= 0) continue;
                    const CellCorner& a = cell.corners[r.side]; const CellCorner& b = cell.corners[(r.side + 1) % nc];
                    if (evenEdge(O.edge[a.seg])) { ++more[O.edge[a.seg]]; continue; }
                    const double w1 = b.seg == a.seg ? b.w : 1.0;
                    addOnSegment(a.seg, a.w + r.u * (w1 - a.w));
                }
                for (const auto& [e, k] : more) if (raiseCount(e, segmentsOf(e) + k)) grew = true;
            }
        } else if (loops.size() == 1 && corners.size() == 4) {
            bool convex = true;
            for (int c : corners) if (turnAt(O, c) < 0) convex = false;
            if (!convex) continue;
            // Each side: its segments from one corner to the next, and where its points lie along it.
            auto side = [&](int c, std::vector<int>& segs, std::vector<double>& at) {
                segs.clear(); at.clear();
                const int from = corners[c], to = corners[(c + 1) % 4];
                for (int s = from; s != to; s = (s + 1) % no) segs.push_back(s);
                double len = 0;
                for (int s : segs) len += segLen[s];
                double run = 0;
                for (size_t k = 0; k + 1 < segs.size(); ++k) { run += segLen[segs[k]]; at.push_back(len > 0 ? run / len : 0); }
                return len;
            };
            for (int pair = 0; pair < 2; ++pair) {
                std::vector<int> segA, segB;
                std::vector<double> atA, atB;
                const double lenA = side(pair, segA, atA), lenB = side(pair + 2, segB, atB);
                if (segA.size() == segB.size()) continue;
                const bool aLonger = segA.size() > segB.size();
                const std::vector<int>& segS = aLonger ? segB : segA;
                const std::vector<double>& atL = aLonger ? atA : atB;
                std::vector<double> atS = aLonger ? atB : atA;
                const double lenS = aLonger ? lenB : lenA;
                int need = (int)(aLonger ? segA.size() - segB.size() : segB.size() - segA.size());
                // Even edges on the shorter side take the extra segments, each to the one whose segments are then
                // longest, so the side ends up as evenly divided as its edges allow.
                {
                    std::map<int, double> even; // edge -> its length
                    for (int s : segS) if (evenEdge(O.edge[s])) even[O.edge[s]] += segLen[s];
                    while (need > 0 && !even.empty()) {
                        int best = -1;
                        double longest = -1;
                        for (const auto& [e, len] : even) { const double l = len / (segmentsOf(e) + 1); if (l > longest) { longest = l; best = e; } }
                        if (!raiseCount(best, segmentsOf(best) + 1)) break;
                        grew = true;
                        --need;
                    }
                }
                // Otherwise, opposite sides run opposite ways round the face, so a point at fraction f of one faces 1 - f
                // of the other.
                std::vector<char> used(atL.size(), 0);
                while (need-- > 0) {
                    int best = -1;
                    double bestGap = -1;
                    for (size_t k = 0; k < atL.size(); ++k) {
                        if (used[k]) continue;
                        const double f = 1 - atL[k];
                        double gap = std::min(f, 1 - f);
                        for (double g : atS) gap = std::min(gap, std::abs(g - f));
                        if (gap > bestGap) { bestGap = gap; best = (int)k; }
                    }
                    if (best < 0 || bestGap <= 1e-9) break;
                    used[best] = 1;
                    const double f = 1 - atL[best];
                    // The segment of the shorter side that holds f, and how far along it.
                    double run = 0;
                    for (int s : segS) {
                        const double next = run + segLen[s] / lenS;
                        if (f <= next || s == segS.back()) {
                            const double w = segLen[s] > 0 ? (f - run) * lenS / segLen[s] : 0.5;
                            if (addOnSegment(s, std::clamp(w, 0.0, 1.0))) atS.push_back(f);
                            break;
                        }
                        run = next;
                    }
                }
            }
        }
    }
    return grew;
}

// A flat face whose outline has an odd number of segments can't be all quads: one triangle stays. A point added to a
// straight edge between two flat faces changes both faces' counts by one, so odd faces are joined in pairs by a chain
// of such edges, each getting one point: the faces at the chain's ends become even, and every face it crosses gains two
// and stays as it was. A four-cornered face is crossed straight, from one side to the facing point of the opposite
// side, so its opposite sides stay equal and its grid straight: the chain is an edge loop running across the part.
// Each odd face is joined to the nearest one not yet joined; one left without a partner keeps its triangle. Returns
// whether any point was added.
bool Builder::evenFlatFaces() {
    const int nf = (int)build.faces.size();
    struct FaceInfo { bool flat = false, odd = false; std::vector<int> corners; PlaneLoop outer; std::map<int, int> sideOf; std::vector<double> segLen; };
    std::vector<FaceInfo> info(nf);
    for (int f = 0; f < nf; ++f) {
        FaceInfo& fi = info[f];
        if (grids[f].type != Surf::Plane || ringOf[f] >= 0) continue;
        const std::vector<PlaneLoop> loops = planeLoops(f);
        if (loops.empty()) continue;
        fi.flat = true;
        int count = 0;
        for (const PlaneLoop& l : loops) count += (int)l.x.size();
        fi.odd = count % 2 != 0;
        fi.outer = loops[0];
        const PlaneLoop& O = fi.outer;
        const int no = (int)O.x.size();
        fi.segLen.resize(no);
        for (int i = 0; i < no; ++i) fi.segLen[i] = std::hypot(O.x[(i + 1) % no] - O.x[i], O.y[(i + 1) % no] - O.y[i]);
        if (loops.size() != 1) continue;
        for (int i = 0; i < no; ++i) {
            if (!O.vertex[i]) continue;
            const int p = (i + no - 1) % no, q = (i + 1) % no;
            const double ax = O.x[i] - O.x[p], ay = O.y[i] - O.y[p], bx = O.x[q] - O.x[i], by = O.y[q] - O.y[i];
            if (std::abs(std::atan2(cross2(ax, ay, bx, by), ax * bx + ay * by)) > 30 * kPi / 180) fi.corners.push_back(i);
        }
        if (fi.corners.size() != 4) { fi.corners.clear(); continue; }
        for (int c = 0; c < 4; ++c)
            for (int s = fi.corners[c]; s != fi.corners[(c + 1) % 4]; s = (s + 1) % no) fi.sideOf[s] = c;
    }
    // Where a point a fraction `at` along side `side` of four-cornered face f falls: its segment and how far along it.
    auto onSide = [&](const FaceInfo& fi, int side, double at, int& seg, double& w) {
        std::vector<int> segs;
        const int no = (int)fi.outer.x.size();
        for (int s = fi.corners[side]; s != fi.corners[(side + 1) % 4]; s = (s + 1) % no) segs.push_back(s);
        double len = 0;
        for (int s : segs) len += fi.segLen[s];
        double run = 0;
        for (int s : segs) {
            if (run + fi.segLen[s] >= at * len || s == segs.back()) { seg = s; w = fi.segLen[s] > 0 ? std::clamp((at * len - run) / fi.segLen[s], 0.0, 1.0) : 0.5; return; }
            run += fi.segLen[s];
        }
    };
    auto sideFraction = [&](const FaceInfo& fi, int seg, double w) { // how far along its side a point of segment seg lies
        const int side = fi.sideOf.at(seg), no = (int)fi.outer.x.size();
        double len = 0, before = 0;
        for (int s = fi.corners[side]; s != fi.corners[(side + 1) % 4]; s = (s + 1) % no) { if (s == seg) before = len + w * fi.segLen[s]; len += fi.segLen[s]; }
        return len > 0 ? before / len : 0.5;
    };
    // The faces across each segment's edge, and that edge's segment on the other face, found by edge and parameter.
    auto otherFace = [&](int f, int e) { for (int g : edges[e].faces) if (g != f) return g; return -1; };
    auto segmentOf = [&](const FaceInfo& fi, int e, double t, double& w) {
        for (size_t s = 0; s < fi.outer.edge.size(); ++s) {
            if (fi.outer.edge[s] != e) continue;
            const double a = fi.outer.t0[s], b = fi.outer.t1[s];
            if ((t - a) * (t - b) <= 0 && a != b) { w = (t - a) / (b - a); return (int)s; }
        }
        return -1;
    };
    bool grew = false;
    std::vector<char> paired(nf, 0);
    for (int start = 0; start < nf; ++start) {
        if (!info[start].flat || !info[start].odd || paired[start]) continue;
        // Breadth first over chains of points: a state is a face entered at a point (edge, parameter), or the start.
        struct Step { int face, edge; double t; int from; };
        std::vector<Step> steps{{start, -1, 0, -1}};
        std::set<int> seen{start};
        int found = -1;
        for (size_t at = 0; at < steps.size() && found < 0; ++at) {
            const Step cur = steps[at];
            const FaceInfo& fi = info[cur.face];
            // The points this chain may leave the face by: straight across a four-cornered face; elsewhere the middle of
            // any outline segment on a free edge.
            std::vector<std::pair<int, double>> exits; // segment, fraction along it
            if (cur.edge >= 0 && !fi.corners.empty()) {
                double w;
                const int s = segmentOf(fi, cur.edge, cur.t, w);
                if (s < 0) continue;
                const int side = (fi.sideOf.at(s) + 2) % 4;
                int seg; double sw;
                onSide(fi, side, 1 - sideFraction(fi, s, w), seg, sw);
                exits.push_back({seg, sw});
            } else if (!fi.corners.empty()) {
                // An odd four-cornered face: a point on a side whose opposite matches it would be matched again
                // (spreadLines), adding two and changing nothing, round after round. Only its unequal pair can change its
                // parity, so the chain leaves by the shorter of those two sides.
                int count[4] = {0, 0, 0, 0};
                for (const auto& [s, side] : fi.sideOf) ++count[side];
                int from = -1;
                for (int pair = 0; pair < 2; ++pair)
                    if (count[pair] != count[pair + 2]) from = count[pair] < count[pair + 2] ? pair : pair + 2;
                for (const auto& [s, side] : fi.sideOf) if (side == from) exits.push_back({s, 0.5});
            } else {
                for (size_t s = 0; s < fi.outer.edge.size(); ++s) exits.push_back({(int)s, 0.5});
            }
            for (const auto& [s, w] : exits) {
                const int e = fi.outer.edge[s];
                if (!freeEdge(e) || e == cur.edge) continue;
                const int g = otherFace(cur.face, e);
                if (g < 0 || !info[g].flat || seen.count(g)) continue;
                seen.insert(g);
                steps.push_back({g, e, fi.outer.t0[s] + w * (fi.outer.t1[s] - fi.outer.t0[s]), (int)at});
                if (info[g].odd && !paired[g]) { found = (int)steps.size() - 1; break; }
            }
        }
        if (found < 0) continue;
        paired[start] = paired[steps[found].face] = 1;
        for (int k = found; k > 0; k = steps[k].from) {
            const EdgeData& d = edges[steps[k].edge];
            (void)d;
            if (putPoint(steps[k].edge, steps[k].t)) grew = true;
        }
    }
    return grew;
}

// Writes only into `out` and `wants` (edges to refine), and reads the shared tables, so faces mesh side by side.
bool Builder::meshFace(int fi, GameMesh& piece, std::vector<std::pair<int, double>>& wants) {
    const FaceRec& rec = build.faces[fi];
    const Grid& g = grids[fi];
    TopoDS_Face ff = TopoDS::Face(rec.face.Oriented(TopAbs_FORWARD));
    BRepAdaptor_Surface surf(ff, true);
    gp_Pln pln;
    if (g.type == Surf::Plane) pln = surf.Plane();
    double pu = surf.IsUPeriodic() ? surf.UPeriod() : 0, pv = surf.IsVPeriodic() ? surf.VPeriod() : 0;

    // Exact flattening per surface type; every result is in real-world meters.
    gp_Pnt apex;
    double sinA = 0;
    gp_Dir coneX, coneY;
    if (g.type == Surf::Cone) { gp_Cone c = surf.Cone(); apex = c.Apex(); sinA = std::abs(std::sin(c.SemiAngle()));
        coneX = c.Position().XDirection(); coneY = c.Position().YDirection(); }
    auto flatten = [&](const Node& n, double& a, double& b) {
        if (g.type == Surf::Cone) {
            // Both from the real point: curve parameters drift near the tip, the angle as much as the distance. A
            // corner's angle from its parameter alone put two points 0.3 mm apart 2 mm apart once flattened. The
            // parameter only picks which turn the angle is on.
            const gp_Vec d(apex, n.p);
            double ang = d.Magnitude() < 1e-12 ? n.u : std::atan2(d.Dot(gp_Vec(coneY)), d.Dot(gp_Vec(coneX)));
            ang += 2 * kPi * std::round((n.u - ang) / (2 * kPi));
            const double rho = n.p.Distance(apex), phi = ang * sinA;
            a = rho * std::cos(phi); b = rho * std::sin(phi);
        } else if (g.type == Surf::Cylinder) { a = n.u * g.su; b = n.v; }
        else if (g.type == Surf::Plane) { a = n.u; b = n.v; }
        else if (g.sphere) { // equal-area disc around the hemisphere's pole, so the pole is one point
            double rho = 2 * g.su * std::sin(0.5 * (kPi / 2 - std::abs(n.v)));
            a = rho * std::cos(n.u); b = rho * std::sin(n.u);
        }
        else { a = n.u * g.su; b = n.v * g.sv; }
    };
    // Cones and spheres bend when flattened, so triangles must be chosen in the flattened layout,
    // or a triangle that is valid in surface space can fold over its neighbor in the UVs.
    const bool bends = g.type == Surf::Cone || g.sphere;
    auto flatNodes = [&](const std::vector<Node>& in) {
        std::vector<Node> out = in;
        if (bends) for (Node& n : out) { double a, b; flatten(n, a, b); n.x = a; n.y = b; }
        return out;
    };

    std::vector<Node> nodes;
    std::map<std::pair<long long, long long>, int> nodeKey;
    auto addNode = [&](double u, double v, const gp_Pnt* p) {
        for (double c : g.us) if (std::abs(u - c) < g.snap[0]) u = c;
        for (double c : g.vs) if (std::abs(v - c) < g.snap[1]) v = c;
        double x = u * g.su, y = v * g.sv;
        auto key = std::make_pair((long long)std::llround(x * 1e7), (long long)std::llround(y * 1e7));
        auto it = nodeKey.find(key);
        if (it != nodeKey.end()) return it->second;
        Node n{x, y, u, v, {}, p != nullptr};
        n.p = p ? *p : surf.Value(u, v);
        n.hasP = true;
        nodes.push_back(n);
        nodeKey[key] = (int)nodes.size() - 1;
        return (int)nodes.size() - 1;
    };

    // Boundary loops from the shared edge divisions; a jump between edges marks another loop.
    std::vector<std::vector<int>> loops;
    std::set<int> junctions; // outline points where one edge hands over to the next
    std::map<int, std::pair<int, double>> nodeOn; // other outline points: their edge and its parameter there
    std::map<std::pair<int, int>, std::pair<int, double>> segmentOwner; // boundary segment -> its edge and parameter
    for (TopExp_Explorer wx(ff, TopAbs_WIRE); wx.More(); wx.Next()) {
        struct Raw { double u, v; gp_Pnt p; bool chainStart; int edge; double t; bool firstOfEdge; };
        std::vector<Raw> raw;
        double lastU = 0, lastV = 0;
        bool have = false;
        for (BRepTools_WireExplorer we(TopoDS::Wire(wx.Current()), ff); we.More(); we.Next()) {
            TopoDS_Edge oe = we.Current();
            int idx = e2f.FindIndex(oe);
            if (idx <= 0) { piece.issues.push_back({Issue::Error, rec.id + ": a boundary edge is missing from the shape."}); return false; }
            const EdgeData& d = edges[idx - 1];
            double pf = 0, pl = 0;
            Handle(Geom2d_Curve) pc;
            if (g.type != Surf::Plane) {
                pc = BRep_Tool::CurveOnSurface(oe, ff, pf, pl);
                if (pc.IsNull()) { piece.issues.push_back({Issue::Error, rec.id + ": a boundary edge has no curve on this surface."}); return false; }
            }
            int n = (int)d.ts.size();
            bool rev = oe.Orientation() == TopAbs_REVERSED;
            // A seam edge really does jump across the surface, which separates loops. Any other
            // edge that jumps is only reported one full turn away, so it gets shifted back.
            bool seam = g.type != Surf::Plane && BRep_Tool::IsClosed(oe, ff);
            double shiftU = 0, shiftV = 0;
            for (int k = 0; k < n; ++k) {
                int i = rev ? n - 1 - k : k;
                double u, v;
                if (g.type == Surf::Plane) ElSLib::Parameters(pln, d.pts[i], u, v);
                else { gp_Pnt2d q = pc->Value(d.ts[i]); u = q.X(); v = q.Y(); }
                bool start = false;
                if (k == 0 && have) {
                    bool jumpU = pu > 0 && std::abs(u - lastU) > pu * 0.5, jumpV = pv > 0 && std::abs(v - lastV) > pv * 0.5;
                    if ((jumpU || jumpV) && seam) start = true;
                    else {
                        if (jumpU) shiftU = std::round((lastU - u) / pu) * pu;
                        if (jumpV) shiftV = std::round((lastV - v) / pv) * pv;
                    }
                }
                u += shiftU; v += shiftV;
                // A corner moved onto a ring's column (setupRings): placed where it now is on this surface, near where
                // the edge put it, and on the wall right on that column.
                if (g.type != Surf::Plane && (k == 0 || k == n - 1))
                    if (const MovedCorner* mc = movedCornerAt(d.pts[i])) {
                        GeomAPI_ProjectPointOnSurf proj(mc->to, BRep_Tool::Surface(ff));
                        if (proj.NbPoints() > 0) {
                            double qu, qv;
                            proj.LowerDistanceParameters(qu, qv);
                            if (pu > 0) qu += pu * std::round((u - qu) / pu);
                            if (pv > 0) qv += pv * std::round((v - qv) / pv);
                            u = qu; v = qv;
                        }
                        if (mc->wall == fi && !g.us.empty()) {
                            double nearest = g.us.front();
                            for (double c : g.us) if (std::abs(c - u) < std::abs(nearest - u)) nearest = c;
                            if (std::abs(nearest - u) < kPi / std::max(3, g.sides)) u = nearest;
                        }
                    }
                raw.push_back({u, v, d.pts[i], start, idx - 1, d.ts[i], k == 0});
                lastU = u; lastV = v; have = true;
            }
        }
        // If the first edge was the one reported a turn away, the whole wire ended up outside the surface range.
        double fu0, fu1, fv0, fv1;
        BRepTools::UVBounds(ff, fu0, fu1, fv0, fv1);
        double meanU = 0;
        for (const Raw& r : raw) meanU += r.u;
        if (!raw.empty()) meanU /= raw.size();
        double wrapU = 0;
        if (pu > 0) { if (meanU < fu0 - 1e-9) wrapU = pu; else if (meanU > fu1 + 1e-9) wrapU = -pu; }

        std::vector<std::vector<int>> chains(1);
        for (size_t ri = 0; ri < raw.size(); ++ri) {
            const Raw& r = raw[ri];
            if (r.chainStart) chains.emplace_back();
            // Where one edge hands over to the next, both report the shared corner, but their curves on the surface
            // can put it a hair apart (curves from intersections are approximations). It's one point: two would leave
            // a step of no length, which the tracing below can't turn at.
            // Only where they're close on the surface too: around a cone's tip, every point is the same in 3D.
            auto sameCorner = [&](const Node& a, double u, double v, const gp_Pnt& p) { return a.p.Distance(p) < kSamePoint && std::abs(a.u - u) < 1e-3 && std::abs(a.v - v) < 1e-3; };
            if ((r.firstOfEdge || edges[r.edge].tiny) && !chains.back().empty() && sameCorner(nodes[chains.back().back()], r.u + wrapU, r.v, r.p)) { junctions.insert(chains.back().back()); continue; }
            int node = addNode(r.u + wrapU, r.v, &r.p);
            if (r.firstOfEdge) junctions.insert(node);
            else nodeOn[node] = {r.edge, r.t};
            if (chains.back().empty() || chains.back().back() != node) {
                if (!chains.back().empty() && !r.firstOfEdge)
                    segmentOwner[{chains.back().back(), node}] = {r.edge, 0.5 * (r.t + raw[ri - 1].t)};
                chains.back().push_back(node);
            }
        }
        // If the wire started mid-loop, its last chain continues into its first.
        if (chains.size() > 1 && chains.front().front() != chains.front().back()) {
            auto& last = chains.back();
            if (!last.empty() && last.back() == chains.front().front()) last.pop_back();
            last.insert(last.end(), chains.front().begin(), chains.front().end());
            chains.erase(chains.begin());
        }
        for (auto& c : chains) {
            if (c.size() > 1 && c.front() == c.back()) c.pop_back();
            if (c.size() > 1) { // the same corner, closing the loop
                const Node& a = nodes[c.front()]; const Node& b = nodes[c.back()];
                if (a.p.Distance(b.p) < kSamePoint && std::abs(a.u - b.u) < 1e-3 && std::abs(a.v - b.v) < 1e-3) c.pop_back();
            }
            if (c.size() >= 3) loops.push_back(c);
        }
    }
    if (loops.empty()) {
        int wires = 0, wireEdges = 0, walked = 0;
        for (TopExp_Explorer wx(ff, TopAbs_WIRE); wx.More(); wx.Next()) {
            ++wires;
            for (TopExp_Explorer ex(wx.Current(), TopAbs_EDGE); ex.More(); ex.Next()) ++wireEdges;
            for (BRepTools_WireExplorer we(TopoDS::Wire(wx.Current()), ff); we.More(); we.Next()) ++walked;
        }
        // Its outline has under three points once divided: a sliver with next to no area, as a flawed cut can leave. It's
        // left out with a warning rather than failing the whole mesh; its edges then show as open in the check.
        piece.issues.push_back({Issue::Warn, rec.id + ": too thin to mesh, so it's left out (" + std::to_string(wires) + " wires, " + std::to_string(wireEdges) + " edges, walked " + std::to_string(walked) + ")."});
        return true;
    }

    // ANVIL_OUTLINE=<face id>: prints the face's outline as it's meshed, to compare the two sides of an edge.
    if (const char* outline = std::getenv("ANVIL_OUTLINE"); outline && rec.id == outline)
        for (size_t l = 0; l < loops.size(); ++l)
            for (int n : loops[l]) std::printf("outline %s loop %zu: uv %.9f %.9f at %.9f %.9f %.9f%s\n", rec.id.c_str(), l, nodes[n].u, nodes[n].v, nodes[n].p.X(), nodes[n].p.Y(), nodes[n].p.Z(), junctions.count(n) ? " corner" : "");
    // A low-resolution chord can cut across a neighbor that the true curve clears, so the outline
    // crosses itself. Those curves get another point and the whole mesh is redone: extra vertices
    // only where needed, shared by both faces of the edge, so the mesh stays closed.
    {
        struct Seg { int a, b; };
        std::vector<Seg> segs;
        for (const auto& l : loops)
            for (size_t i = 0; i < l.size(); ++i) segs.push_back({l[i], l[(i + 1) % l.size()]});
        const std::vector<Node> layout = flatNodes(nodes);
        auto request = [&](const Seg& s) {
            auto it = segmentOwner.find({s.a, s.b});
            if (it == segmentOwner.end()) return;
            const EdgeData& d = edges[it->second.first];
            if (d.isLine || d.degenerate) return;
            wants.push_back({it->second.first, it->second.second}); // added to refine in face order once all faces are done
        };
        for (size_t i = 0; i < segs.size(); ++i)
            for (size_t j = i + 1; j < segs.size(); ++j) {
                const Seg& s = segs[i]; const Seg& q = segs[j];
                if (s.a == q.a || s.a == q.b || s.b == q.a || s.b == q.b) continue;
                const Node& A = layout[s.a]; const Node& B = layout[s.b]; const Node& C = layout[q.a]; const Node& D = layout[q.b];
                double d1 = cross2(B.x - A.x, B.y - A.y, C.x - A.x, C.y - A.y), d2 = cross2(B.x - A.x, B.y - A.y, D.x - A.x, D.y - A.y);
                double d3 = cross2(D.x - C.x, D.y - C.y, A.x - C.x, A.y - C.y), d4 = cross2(D.x - C.x, D.y - C.y, B.x - C.x, B.y - C.y);
                if (d1 * d2 < 0 && d3 * d4 < 0) { request(s); request(q); }
            }
    }

    // Half-edge graph: boundary runs one way with material on its left, grid lines run both ways.
    std::map<std::pair<int, int>, bool> half;
    for (const auto& l : loops)
        for (size_t i = 0; i < l.size(); ++i) half[{l[i], l[(i + 1) % l.size()]}] = true;
    std::vector<int> boundaryNodes;
    for (const auto& l : loops) boundaryNodes.insert(boundaryNodes.end(), l.begin(), l.end());

    auto interiorLine = [&](double line, bool isColumn) {
        std::vector<std::pair<double, int>> stops;
        double c = isColumn ? line * g.su : line * g.sv;
        for (int n : boundaryNodes) {
            double a = isColumn ? nodes[n].x : nodes[n].y, b = isColumn ? nodes[n].y : nodes[n].x;
            if (std::abs(a - c) < 1e-6) stops.push_back({b, n});
        }
        const auto& other = isColumn ? g.vs : g.us;
        for (double o : other) {
            double u = isColumn ? line : o, v = isColumn ? o : line;
            if (pointInLoops(loops, nodes, u * g.su, v * g.sv))
                stops.push_back({isColumn ? v * g.sv : u * g.su, addNode(u, v, nullptr)});
        }
        std::sort(stops.begin(), stops.end());
        // On a sphere a row flattens to a circle, but its points are joined by straight chords, which cut inside
        // the circle. An outline just beside the row can then stick out past a chord, and the triangles overlap.
        // Where a chord crosses the outline once flattened, it gets a point at its middle, until none does.
        if (g.sphere && !isColumn && stops.size() > 1) {
            auto flatOf = [&](int k) { double a, b; flatten(nodes[k], a, b); return std::make_pair(a, b); };
            auto segmentsCross = [](std::pair<double, double> A, std::pair<double, double> B, std::pair<double, double> C, std::pair<double, double> D) {
                const double d1 = cross2(B.first - A.first, B.second - A.second, C.first - A.first, C.second - A.second);
                const double d2 = cross2(B.first - A.first, B.second - A.second, D.first - A.first, D.second - A.second);
                const double d3 = cross2(D.first - C.first, D.second - C.second, A.first - C.first, A.second - C.second);
                const double d4 = cross2(D.first - C.first, D.second - C.second, B.first - C.first, B.second - C.second);
                return d1 * d2 < 0 && d3 * d4 < 0;
            };
            // Only crossings the flattening makes: where the outline truly crosses the row on the surface, that's a
            // place the row leaves the face, which splitting can't mend.
            auto crosses = [&](int a, int b) {
                const auto A = flatOf(a), B = flatOf(b);
                const std::pair<double, double> Au{nodes[a].x, nodes[a].y}, Bu{nodes[b].x, nodes[b].y};
                for (const auto& l : loops)
                    for (size_t i = 0; i < l.size(); ++i) {
                        const int c = l[i], d = l[(i + 1) % l.size()];
                        if (c == a || c == b || d == a || d == b) continue;
                        if (segmentsCross(A, B, flatOf(c), flatOf(d)) && !segmentsCross(Au, Bu, {nodes[c].x, nodes[c].y}, {nodes[d].x, nodes[d].y})) return true;
                    }
                return false;
            };
            std::vector<std::pair<double, int>> refined{stops[0]};
            std::function<void(int, int, int)> split = [&](int a, int b, int depth) {
                const double mu = 0.5 * (nodes[a].u + nodes[b].u);
                // Only a point on the face: where the outline dips across the row, a chord's middle can be off it.
                if (depth < 3 && crosses(a, b) && pointInLoops(loops, nodes, mu * g.su, line * g.sv)) {
                    const int mid = addNode(mu, line, nullptr);
                    if (mid != a && mid != b) {
                        split(a, mid, depth + 1);
                        refined.push_back({nodes[mid].u * g.su, mid});
                        split(mid, b, depth + 1);
                        return;
                    }
                }
            };
            for (size_t i = 0; i + 1 < stops.size(); ++i) {
                const int a = stops[i].second, b = stops[i + 1].second;
                const double mx = 0.5 * (nodes[a].x + nodes[b].x), my = 0.5 * (nodes[a].y + nodes[b].y);
                // A piece of the outline that runs along the row is the edge's own, shared with the next face: a
                // point added to it here alone would leave that face without it.
                const bool outline = half.count({a, b}) || half.count({b, a});
                if (a != b && !outline && pointInLoops(loops, nodes, mx, my)) split(a, b, 0);
                refined.push_back(stops[i + 1]);
            }
            stops = refined;
        }
        for (size_t i = 0; i + 1 < stops.size(); ++i) {
            int a = stops[i].second, b = stops[i + 1].second;
            if (a == b) continue;
            double mx = 0.5 * (nodes[a].x + nodes[b].x), my = 0.5 * (nodes[a].y + nodes[b].y);
            if (half.count({a, b}) || half.count({b, a})) continue;
            if (!pointInLoops(loops, nodes, mx, my)) continue;
            if (g.inBox(0.5 * (nodes[a].u + nodes[b].u), 0.5 * (nodes[a].v + nodes[b].v))) continue; // a boxed hole's ring goes there
            half[{a, b}] = true;
            half[{b, a}] = true;
            bool isCut = isColumn ? std::find_if(g.cuts.begin(), g.cuts.end(), [&](double u) { return std::abs(u - line) < 1e-7; }) != g.cuts.end()
                                  : g.equatorCut && std::abs(line) < 1e-7;
            if (isCut) {
                const gp_Pnt& p = nodes[a].p; const gp_Pnt& q = nodes[b].p;
                piece.cutSegs.push_back({p.X(), p.Y(), p.Z(), q.X(), q.Y(), q.Z()});
            }
        }
    };
    for (double u : g.us) interiorLine(u, true);
    for (double v : g.vs) interiorLine(v, false);
    // Simple mode, a flat face: its lines (faceRays), each from an outline point to where it meets a loop, ending on
    // the point there (featureLines put one where it could) or the nearest one; where two lines cross, a point on both.
    if (simple && g.type == Surf::Plane && !loops.empty()) {
        std::vector<std::vector<int>> L = loops;
        std::stable_sort(L.begin(), L.end(), [&](const std::vector<int>& a, const std::vector<int>& b) { return cycleArea(nodes, a) > cycleArea(nodes, b); });
        if (cycleArea(nodes, L[0]) > 0) {
            std::vector<std::vector<std::pair<double, double>>> pts(L.size());
            std::vector<std::vector<char>> corner(L.size());
            std::vector<std::vector<std::array<double, 2>>> incoming(L.size());
            std::vector<std::vector<int>> inMirror(L.size());
            for (size_t l = 0; l < L.size(); ++l) {
                const int n = (int)L[l].size();
                for (int i = 0; i < n; ++i) {
                    const Node& p = nodes[L[l][(i + n - 1) % n]]; const Node& c = nodes[L[l][i]]; const Node& q = nodes[L[l][(i + 1) % n]];
                    pts[l].push_back({c.x, c.y});
                    const double ax = c.x - p.x, ay = c.y - p.y, bx = q.x - c.x, by = q.y - c.y;
                    corner[l].push_back(junctions.count(L[l][i]) && std::abs(std::atan2(cross2(ax, ay, bx, by), ax * bx + ay * by)) > 30 * kPi / 180);
                    double dx = std::nan(""), dy = std::nan("");
                    auto on = nodeOn.find(L[l][i]);
                    if (on == nodeOn.end() || !incomingDir(fi, on->second.first, on->second.second, pln, dx, dy)) dx = dy = std::nan("");
                    if (c.hasP) levelArriving(fi, pln, c.p, g.su, g.sv, dx, dy);
                    inMirror[l].push_back(c.hasP ? mirrorArriving(fi, pln, c.p, g.su, g.sv, dx, dy) : -1);
                    incoming[l].push_back({dx, dy});
                }
            }
            const std::vector<MirrorRay> cut = mirrorRaysIn(fi, pln, g.su, g.sv);
            std::vector<std::pair<int, int>> chords;
            const char* rayDebug = std::getenv("ANVIL_RAYS"); // a face id: prints its lines and what became of each
            const bool showRays = rayDebug && rec.id == rayDebug;
            for (const FaceRay& r : faceRays(pts, corner, incoming, &inMirror, &cut)) {
                const std::vector<int>& to = L[r.toLoop];
                const int n = (int)to.size();
                const Node& a = nodes[to[r.toSegment]]; const Node& b = nodes[to[(r.toSegment + 1) % n]];
                const double hx = a.x + r.w * (b.x - a.x), hy = a.y + r.w * (b.y - a.y);
                const int end = r.w < 0.5 ? to[r.toSegment] : to[(r.toSegment + 1) % n]; // the point there, or the nearer end
                const int start = L[r.fromLoop][r.fromPoint];
                if (showRays) std::printf("ray %s: loop %d (%.4f %.4f) -> loop %d hit (%.4f %.4f) w %.3f, ends at (%.4f %.4f)\n", rec.id.c_str(), r.fromLoop, nodes[start].x, nodes[start].y,
                                          r.toLoop, hx, hy, r.w, nodes[end].x, nodes[end].y);
                if (start == end || half.count({start, end}) || half.count({end, start})) continue;
                // Snapped to a point, a line must still lie in the face, cross no outline, and not lie along another
                // line; one that would is left out (an n-gon there instead), never bent.
                const Node& A = nodes[start]; const Node& B = nodes[end];
                if (A.p.Distance(B.p) < 1e-7) continue; // no line between points that are one point
                if (!pointInLoops(L, nodes, 0.5 * (A.x + B.x), 0.5 * (A.y + B.y))) continue;
                bool clear = true;
                for (const auto& l : L)
                    for (size_t k = 0; k < l.size() && clear; ++k) {
                        const int c = l[k], d = l[(k + 1) % l.size()];
                        // Nor may it pass through a point of one: rounding puts that point on either side, so segCross
                        // can miss it (a capital A's line ran along its hole's edge, tests/parts/text_a_line_along_hole.anv).
                        if (c != start && c != end) {
                            const Node& C = nodes[c];
                            const double ux = B.x - A.x, uy = B.y - A.y, len2 = ux * ux + uy * uy, s = ((C.x - A.x) * ux + (C.y - A.y) * uy) / len2;
                            if (s > 0 && s < 1 && std::abs(cross2(ux, uy, C.x - A.x, C.y - A.y)) <= 1e-9 * len2) { clear = false; break; }
                        }
                        if (c == start || c == end || d == start || d == end) continue;
                        if (segCross(A, B, nodes[c], nodes[d])) clear = false;
                    }
                for (const auto& [c, d] : chords) {
                    if (!clear) break;
                    const Node& C = nodes[c]; const Node& D = nodes[d];
                    const double len = std::hypot(B.x - A.x, B.y - A.y);
                    const bool parallel = std::abs(cross2(B.x - A.x, B.y - A.y, D.x - C.x, D.y - C.y)) <= 1e-9 * len * std::hypot(D.x - C.x, D.y - C.y);
                    const bool inLine = std::abs(cross2(B.x - A.x, B.y - A.y, C.x - A.x, C.y - A.y)) <= 1e-9 * len * len;
                    if (parallel && inLine) { // on one line: overlapping if their spans along it meet
                        auto at = [&](const Node& P) { return ((P.x - A.x) * (B.x - A.x) + (P.y - A.y) * (B.y - A.y)) / (len * len); };
                        const double s0 = std::min(at(C), at(D)), s1 = std::max(at(C), at(D));
                        if (s1 > 1e-9 && s0 < 1 - 1e-9) clear = false;
                    }
                }
                if (clear) chords.push_back({start, end});
            }
            // Crossings split both lines at a shared point.
            std::vector<std::vector<std::pair<double, int>>> along(chords.size());
            for (size_t i = 0; i < chords.size(); ++i)
                for (size_t j = i + 1; j < chords.size(); ++j) {
                    const auto [a, b] = chords[i]; const auto [c, d] = chords[j];
                    if (a == c || a == d || b == c || b == d) continue;
                    const Node& A = nodes[a]; const Node& B = nodes[b]; const Node& C = nodes[c]; const Node& D = nodes[d];
                    const double den = cross2(B.x - A.x, B.y - A.y, D.x - C.x, D.y - C.y);
                    if (std::abs(den) < 1e-300) continue;
                    const double s = cross2(C.x - A.x, C.y - A.y, D.x - C.x, D.y - C.y) / den, t = cross2(C.x - A.x, C.y - A.y, B.x - A.x, B.y - A.y) / den;
                    if (s <= 1e-9 || s >= 1 - 1e-9 || t <= 1e-9 || t >= 1 - 1e-9) continue;
                    const double x = A.x + s * (B.x - A.x), y = A.y + s * (B.y - A.y);
                    // A crossing within a hair of a line's end is that end, not a new point beside it.
                    const double hair = 1e-6 * std::max({std::hypot(B.x - A.x, B.y - A.y), std::hypot(D.x - C.x, D.y - C.y), 1e-300});
                    bool atEnd = false;
                    for (const Node* P : {&A, &B, &C, &D}) if (std::hypot(P->x - x, P->y - y) < hair) atEnd = true;
                    if (atEnd) continue;
                    const int m = addNode(x / g.su, y / g.sv, nullptr);
                    along[i].push_back({s, m});
                    along[j].push_back({t, m});
                }
            for (size_t i = 0; i < chords.size(); ++i) {
                std::vector<std::pair<double, int>> stops = along[i];
                stops.push_back({0, chords[i].first});
                stops.push_back({1, chords[i].second});
                std::sort(stops.begin(), stops.end());
                for (size_t k = 0; k + 1 < stops.size(); ++k) {
                    const int a = stops[k].second, b = stops[k + 1].second;
                    if (a == b || half.count({a, b}) || half.count({b, a})) continue;
                    half[{a, b}] = true;
                    half[{b, a}] = true;
                }
            }
        }
    }

    // Trace the cells of the graph, always keeping the cell on the left. If grid lines tangle with a
    // boundary that touches itself, the outline alone still gives a valid, closed, coarser face.
    std::vector<std::vector<int>> outers, holes;
    for (int attempt = 0; attempt < 2; ++attempt) {
    if (attempt == 1) {
        half.clear();
        for (const auto& l : loops)
            for (size_t i = 0; i < l.size(); ++i) half[{l[i], l[(i + 1) % l.size()]}] = true;
    }
    outers.clear();
    holes.clear();
    bool traced = true;
    std::map<int, std::vector<int>> out;
    for (const auto& [he, used] : half) out[he.first].push_back(he.second);
    std::set<std::pair<int, int>> done;
    for (const auto& [he, used] : half) {
        if (done.count(he)) continue;
        std::vector<int> cyc;
        std::pair<int, int> cur = he;
        bool bad = false;
        while (!done.count(cur)) {
            done.insert(cur);
            cyc.push_back(cur.first);
            int a = cur.first, b = cur.second;
            const auto& opts = out[b];
            if (opts.empty()) { bad = true; break; }
            double back = std::atan2(nodes[a].y - nodes[b].y, nodes[a].x - nodes[b].x);
            int best = -1;
            double bestTurn = 1e9;
            for (int c : opts) {
                double ang = std::atan2(nodes[c].y - nodes[b].y, nodes[c].x - nodes[b].x);
                double turn = back - ang; // clockwise sweep from the way back
                while (turn <= 1e-9) turn += 2 * kPi;
                while (turn > 2 * kPi + 1e-9) turn -= 2 * kPi;
                if (turn < bestTurn) { bestTurn = turn; best = c; }
            }
            cur = {b, best};
        }
        if (bad || cur != he) { traced = false; break; }
        double area = cycleArea(nodes, cyc);
        if (area > 1e-12) outers.push_back(cyc);
        else if (area < -1e-12) holes.push_back(cyc);
    }
    if (traced) break;
    if (attempt == 1) { piece.issues.push_back({Issue::Error, rec.id + ": face boundary could not be traced."}); return false; }
    }

    // Holes go to the smallest cell that contains them.
    std::vector<std::vector<std::vector<int>>> cellHoles(outers.size());
    for (const auto& h : holes) {
        int best = -1;
        double bestA = 1e300;
        const Node& p = nodes[h[0]];
        for (size_t i = 0; i < outers.size(); ++i) {
            std::vector<std::vector<int>> one{outers[i]};
            double a = cycleArea(nodes, outers[i]);
            if (a < bestA && pointInLoops(one, nodes, p.x, p.y)) { bestA = a; best = (int)i; }
        }
        if (best < 0) { piece.issues.push_back({Issue::Error, rec.id + ": a hole has no enclosing region."}); return false; }
        cellHoles[best].push_back(h);
    }

    std::vector<std::array<int, 3>> tris;
    std::vector<int> triCells;
    const std::vector<Node> layout = flatNodes(nodes);
    int nextStripCell = (int)outers.size();
    // On a curved face, the grid cells a hole or the outline cuts into odd shapes are merged into one region each, bounded
    // by the nearest whole grid lines, and that region is meshed as a flat face is: a ring round a hole (ringLadder),
    // so a crossing tube's lines carry on onto the wall, or chords (quadRegion). Clean cells keep their quads. It works
    // in the surface's scaled parameters, where every other cell's triangles are wound too; a cone's unrolling bends
    // them a little but keeps them turned the same way. Not on spheres, whose parameters pinch at the poles; never
    // across a drawn seam, since the cells either side of one are separate islands.
    std::vector<char> inRegion(outers.size(), 0);
    if (grids[fi].type != Surf::Plane && !g.sphere && !simple) {
        // A cone's regions are meshed in its unrolled layout, where its triangles must not fold; turned over if the
        // unrolling mirrors the surface, so loops still run counter-clockwise. New points are mapped back exactly: the
        // distance from the tip gives v, the unrolled angle u, on the turn nearest the region's own points. Working in a
        // cone's raw parameters folded triangles near its tip (tests/regress/cone_angle_near_tip).
        const bool unrolled = g.type == Surf::Cone;
        const size_t known = nodes.size();
        std::vector<std::pair<double, double>> param;
        double mirror = 1, uRef = 0, vRef = 0;
        if (unrolled) {
            double s = 0;
            for (const auto& o : outers) s += cycleArea(layout, o);
            mirror = s < 0 ? -1 : 1;
            for (size_t i = 0; i < known; ++i) { param.push_back({nodes[i].x, nodes[i].y}); nodes[i].x = mirror * layout[i].x; nodes[i].y = layout[i].y; }
        }
        auto toSurface = [&](double x, double y, double& u, double& v) {
            const gp_Cone c = surf.Cone();
            const double a = mirror * x, b = y, rho = std::hypot(a, b), turn = 2 * kPi / sinA;
            u = std::atan2(b, a) / sinA;
            u += turn * std::round((uRef - u) / turn);
            const double vApex = -c.RefRadius() / std::sin(c.SemiAngle());
            v = vApex + (vRef >= vApex ? rho : -rho);
        };
        std::map<std::pair<int, int>, int> segCell;
        for (size_t i = 0; i < outers.size(); ++i)
            for (size_t k = 0; k < outers[i].size(); ++k) segCell[{outers[i][k], outers[i][(k + 1) % outers[i].size()]}] = (int)i;
        auto bad = [&](size_t i) { return outers[i].size() != 4 || !cellHoles[i].empty(); };
        auto onSeamCut = [&](int n) { for (double c : g.cuts) if (std::abs(nodes[n].u - c) < 1e-7) return true; return false; };
        std::vector<int> parent(outers.size());
        std::iota(parent.begin(), parent.end(), 0);
        std::function<int(int)> root = [&](int a) { return parent[a] == a ? a : parent[a] = root(parent[a]); };
        for (size_t i = 0; i < outers.size(); ++i) {
            if (!bad(i)) continue;
            for (size_t k = 0; k < outers[i].size(); ++k) {
                const int a = outers[i][k], b = outers[i][(k + 1) % outers[i].size()];
                auto it = segCell.find({b, a});
                if (it == segCell.end() || !bad(it->second) || (onSeamCut(a) && onSeamCut(b))) continue;
                parent[root((int)i)] = root(it->second);
            }
        }
        // Each region grows to the whole block of grid cells it spans, so its outline is a rectangle of grid lines
        // (or the face's edge) that cuts between holes cleanly (holeCellRings); regions whose blocks meet merge.
        std::vector<char> member(outers.size(), 0);
        for (size_t i = 0; i < outers.size(); ++i) member[i] = bad(i);
        std::vector<std::array<double, 2>> centre(outers.size());
        for (size_t i = 0; i < outers.size(); ++i) {
            double u = 0, v = 0;
            for (int n : outers[i]) { u += nodes[n].u; v += nodes[n].v; }
            centre[i] = {u / outers[i].size(), v / outers[i].size()};
        }
        for (bool grew = true; grew;) {
            grew = false;
            std::map<int, std::array<double, 4>> box; // per region: u and v extent of its cells' points
            for (size_t i = 0; i < outers.size(); ++i) {
                if (!member[i]) continue;
                auto [it, fresh] = box.try_emplace(root((int)i), std::array<double, 4>{1e300, -1e300, 1e300, -1e300});
                for (int n : outers[i]) { auto& b = it->second; b[0] = std::min(b[0], nodes[n].u); b[1] = std::max(b[1], nodes[n].u); b[2] = std::min(b[2], nodes[n].v); b[3] = std::max(b[3], nodes[n].v); }
            }
            for (const auto& [r, b] : box)
                for (size_t i = 0; i < outers.size(); ++i) {
                    if (centre[i][0] <= b[0] || centre[i][0] >= b[1] || centre[i][1] <= b[2] || centre[i][1] >= b[3]) continue;
                    if (member[i] && root((int)i) == root(r)) continue;
                    bool seam = false; // never across a drawn seam
                    for (double c : g.cuts) if (c > std::min(centre[i][0], b[0]) && c < std::max(centre[i][0], b[1]) && c > b[0] && c < b[1]) seam = true;
                    if (seam) continue;
                    member[i] = 1;
                    parent[root((int)i)] = root(r);
                    grew = true;
                }
        }
        std::map<int, std::vector<int>> groups;
        for (size_t i = 0; i < outers.size(); ++i) if (member[i]) groups[root((int)i)].push_back((int)i);
        auto newNode = [&](double x, double y) {
            if (!unrolled) return addNode(x / g.su, y / g.sv, nullptr);
            double u, v;
            toSurface(x, y, u, v);
            const int id = addNode(u, v, nullptr);
            nodes[id].x = x; nodes[id].y = y; // kept in the layout while the regions are meshed
            return id;
        };
        for (const auto& [r, cells] : groups) {
            uRef = vRef = 0;
            for (int c : cells) for (int n : outers[c]) { uRef += nodes[n].u; vRef += nodes[n].v; }
            size_t count = 0;
            for (int c : cells) count += outers[c].size();
            uRef /= std::max<size_t>(1, count); vRef /= std::max<size_t>(1, count);
            // The region's outline: its cells' sides and holes, less the sides two of its cells share.
            std::set<std::pair<int, int>> sides;
            auto addLoop = [&](const std::vector<int>& l) {
                for (size_t k = 0; k < l.size(); ++k) {
                    const std::pair<int, int> s{l[k], l[(k + 1) % l.size()]};
                    if (sides.erase({s.second, s.first}) == 0) sides.insert(s);
                }
            };
            for (int c : cells) { addLoop(outers[c]); for (const auto& h : cellHoles[c]) addLoop(h); }
            // Traced into loops, keeping the region on the left where a point has two ways out.
            std::map<int, std::vector<int>> out;
            for (const auto& s : sides) out[s.first].push_back(s.second);
            std::set<std::pair<int, int>> used;
            std::vector<std::vector<int>> outerLoops, holeLoops;
            bool traced = true;
            for (const auto& s : sides) {
                if (used.count(s)) continue;
                std::vector<int> loop;
                std::pair<int, int> cur = s;
                while (!used.count(cur)) {
                    used.insert(cur);
                    loop.push_back(cur.first);
                    const int a = cur.first, b = cur.second;
                    const double back = std::atan2(nodes[a].y - nodes[b].y, nodes[a].x - nodes[b].x);
                    int best = -1;
                    double bestTurn = 1e9;
                    for (int c : out[b]) {
                        if (used.count({b, c}) && std::make_pair(b, c) != s) continue; // the loop may only close where it began
                        double turn = back - std::atan2(nodes[c].y - nodes[b].y, nodes[c].x - nodes[b].x);
                        while (turn <= 1e-9) turn += 2 * kPi;
                        while (turn > 2 * kPi + 1e-9) turn -= 2 * kPi;
                        if (turn < bestTurn) { bestTurn = turn; best = c; }
                    }
                    if (best < 0) break;
                    cur = {b, best};
                }
                if (cur != s || loop.size() < 3) { traced = false; break; }
                (cycleArea(nodes, loop) > 0 ? outerLoops : holeLoops).push_back(loop);
            }
            if (std::getenv("ANVIL_QDEBUG")) std::printf("region on %s: %zu cells, traced %d, %zu outer, %zu holes\n", rec.id.c_str(), cells.size(), (int)traced, outerLoops.size(), holeLoops.size());
            if (!traced || outerLoops.size() != 1) continue;
            std::vector<std::array<int, 4>> quads;
            std::vector<std::array<int, 3>> rest;
            const size_t before = nodes.size();
            bool ok = holeLoops.size() == 1 && (ringRows(nodes, newNode, outerLoops[0], holeLoops[0], quads, &rest) || ringLadder(nodes, outerLoops[0], holeLoops[0], quads, &rest));
            // A region along the face's edge without a hole: the cut cells between the last whole grid line and the
            // edge, where a neighbour's lines put points between this face's own. It's a strip: its outline is one run
            // along the face's edge and one along grid lines, laddered together (stripLadder), so the difference in
            // counts becomes a few spread transitions and the strip stays one row of quads.
            if (!ok && holeLoops.empty()) {
                const std::vector<int>& L = outerLoops[0];
                const int n = (int)L.size();
                std::set<std::pair<int, int>> rim; // the face's own outline, the way its loops run
                for (const auto& l : loops) for (size_t k = 0; k < l.size(); ++k) rim.insert({l[k], l[(k + 1) % l.size()]});
                std::vector<char> along(n);
                int runs = 0;
                for (int k = 0; k < n; ++k) along[k] = rim.count({L[k], L[(k + 1) % n]}) ? 1 : 0;
                for (int k = 0; k < n; ++k) if (along[k] && !along[(k + n - 1) % n]) ++runs;
                if (runs == 1) {
                    int a = 0;
                    while (!(along[a] && !along[(a + n - 1) % n])) ++a; // the run's first segment starts at L[a]
                    int b = a;
                    while (along[b % n]) ++b;                           // and its last ends at L[b]
                    std::vector<int> lower, upper;
                    for (int k = a; k <= b; ++k) lower.push_back(L[k % n]);
                    for (int k = a + n; k >= b; --k) upper.push_back(L[k % n]); // back from L[a] round to L[b]
                    std::vector<std::array<int, 4>> q;
                    std::vector<std::array<int, 3>> t;
                    if (lower.size() >= 2 && upper.size() >= 2 && stripRows(nodes, newNode, lower, upper, q, &t)) {
                        double sum = 0;
                        for (const auto& x : q) sum += cycleArea(nodes, std::vector<int>(x.begin(), x.end()));
                        for (const auto& x : t) sum += cycleArea(nodes, std::vector<int>(x.begin(), x.end()));
                        const double area = cycleArea(nodes, L);
                        if (std::abs(sum - area) <= 1e-9 * std::max(std::abs(area), 1e-300)) { quads = q; rest = t; ok = true; }
                    }
                }
            }
            if (!ok && holeLoops.size() >= 2) { quads.clear(); ok = holeCellRings(nodes, newNode, outerLoops[0], holeLoops, quads, rest); }
            if (!ok) { quads.clear(); rest.clear(); ok = quadRegion(nodes, newNode, outerLoops[0], holeLoops, quads, rest) || !rest.empty(); }
            for (size_t k = before; k < nodes.size(); ++k) { // new points, smoothed: back onto the surface
                if (unrolled) toSurface(nodes[k].x, nodes[k].y, nodes[k].u, nodes[k].v);
                else { nodes[k].u = nodes[k].x / g.su; nodes[k].v = nodes[k].y / g.sv; }
                nodes[k].p = surf.Value(nodes[k].u, nodes[k].v);
            }
            if (!ok) continue;
            for (const auto& q : quads) {
                auto area = [&](int a, int b, int c) { return cross2(nodes[b].x - nodes[a].x, nodes[b].y - nodes[a].y, nodes[c].x - nodes[a].x, nodes[c].y - nodes[a].y); };
                const bool firstOk = area(q[0], q[1], q[2]) > 0 && area(q[0], q[2], q[3]) > 0;
                if (firstOk) { tris.push_back({q[0], q[1], q[2]}); tris.push_back({q[0], q[2], q[3]}); }
                else { tris.push_back({q[1], q[2], q[3]}); tris.push_back({q[1], q[3], q[0]}); }
                triCells.push_back(nextStripCell);
                triCells.push_back(nextStripCell++);
            }
            for (const auto& t : rest) { tris.push_back(t); triCells.push_back(-1); }
            for (int c : cells) inRegion[c] = 1;
        }
        if (unrolled) { // back to the parameters every other step works in
            for (size_t i = 0; i < known; ++i) { nodes[i].x = param[i].first; nodes[i].y = param[i].second; }
            for (size_t i = known; i < nodes.size(); ++i) { nodes[i].x = nodes[i].u * g.su; nodes[i].y = nodes[i].v * g.sv; }
        }
    }
    for (size_t i = 0; i < outers.size(); ++i) {
        if (inRegion[i]) continue;
        std::vector<int> poly = outers[i];
        auto hs = cellHoles[i];
        // Flattening can mirror a cell. The triangulator needs it counter-clockwise; the original
        // winding is restored afterwards, because the winding decision below relies on it.
        bool mirrored = cycleArea(layout, poly) < 0;
        if (mirrored) {
            std::reverse(poly.begin(), poly.end());
            for (auto& h : hs) std::reverse(h.begin(), h.end());
        }
        size_t first = tris.size();
        // In the simple mode a flat cell without a hole is a polygon as it is: a quad if four-sided, an n-gon otherwise.
        const bool flat = grids[fi].type == Surf::Plane && !(simple && hs.empty());
        // On a flat face, zipping a hole to its outline only gives quads when both have the same count; otherwise it fans.
        bool ring = hs.size() == 1 && !flat && zipRing(layout, poly, hs[0], tris);
        bool convexCap = flat && hs.empty() && poly.size() >= 5; // strips across, the cheapest cap (Design.md)
        for (int k = 0, count = (int)poly.size(); k < count && convexCap; ++k) {
            const Node& p = layout[poly[k]]; const Node& q = layout[poly[(k + 1) % count]]; const Node& r = layout[poly[(k + 2) % count]];
            if (cross2(q.x - p.x, q.y - p.y, r.x - q.x, r.y - q.y) <= 1e-12) convexCap = false;
        }
        // A flat face with four corners whose opposite sides have the same count (spreadLines sees to it): a straight grid
        // between them, each inner point blended from all four sides (a Coons patch), so lines run straight across.
        std::vector<std::array<int, 4>> grid;
        std::vector<std::array<int, 3>> gridTris;
        auto newNode = [&](double x, double y) { return addNode(x / g.su, y / g.sv, nullptr); };
        const size_t before = nodes.size();
        // A flat face with one hole: rings of quads between it and the outline (ringRows, else one ringLadder). With as
        // many points round the outline as the hole has (spreadLines' rays) that's one quad per hole point.
        if (!ring && flat && hs.size() == 1 && (simple || !ringRows(nodes, newNode, poly, hs[0], grid, &gridTris))) ringLadder(nodes, poly, hs[0], grid, &gridTris);
        // Several holes: a cell each (holeCellRings), each a ring of its own.
        if (!ring && flat && hs.size() >= 2) holeCellRings(nodes, newNode, poly, hs, grid, gridTris);
        if (!ring && flat && hs.empty() && poly.size() > 4 && grid.empty()) {
            const int n = (int)poly.size();
            std::vector<int> corner;
            for (int k = 0; k < n; ++k) {
                if (!junctions.count(poly[k])) continue;
                const Node& p = nodes[poly[(k + n - 1) % n]]; const Node& c = nodes[poly[k]]; const Node& q = nodes[poly[(k + 1) % n]];
                const double ax = c.x - p.x, ay = c.y - p.y, bx = q.x - c.x, by = q.y - c.y;
                if (std::abs(std::atan2(cross2(ax, ay, bx, by), ax * bx + ay * by)) > 30 * kPi / 180) corner.push_back(k);
            }
            auto count = [&](int c) { return (corner[(c + 1) % 4] - corner[c] + n) % n; };
            if (std::getenv("ANVIL_QDEBUG")) {
                std::printf("four-sided? %s: %zu corners", rec.id.c_str(), corner.size());
                if (corner.size() == 4) std::printf(", sides %d %d %d %d", count(0), count(1), count(2), count(3));
                std::printf("\n");
            }
            if (corner.size() == 4 && count(0) == count(2) && count(1) == count(3)) {
                const int cols = count(0), rows = count(1);
                // The four sides as point lists, each in the direction its grid index grows: bottom and top along the
                // columns, left and right along the rows.
                auto run = [&](int c, bool backward) {
                    std::vector<int> s;
                    for (int k = 0; k <= count(c); ++k) s.push_back(poly[(corner[c] + k) % n]);
                    if (backward) std::reverse(s.begin(), s.end());
                    return s;
                };
                const std::vector<int> bottom = run(0, false), right = run(1, false), top = run(2, true), left = run(3, true);
                auto fractions = [&](const std::vector<int>& s) {
                    std::vector<double> f(s.size(), 0);
                    for (size_t k = 1; k < s.size(); ++k) f[k] = f[k - 1] + std::hypot(nodes[s[k]].x - nodes[s[k - 1]].x, nodes[s[k]].y - nodes[s[k - 1]].y);
                    for (double& v : f) v /= std::max(f.back(), 1e-300);
                    return f;
                };
                const std::vector<double> fb = fractions(bottom), ft = fractions(top), fl = fractions(left), fr = fractions(right);
                auto along = [&](const std::vector<int>& s, const std::vector<double>& f, double w, double& x, double& y) {
                    size_t k = 1;
                    while (k + 1 < s.size() && f[k] < w) ++k;
                    const double span = f[k] - f[k - 1], a = span > 0 ? (w - f[k - 1]) / span : 0;
                    x = nodes[s[k - 1]].x + a * (nodes[s[k]].x - nodes[s[k - 1]].x);
                    y = nodes[s[k - 1]].y + a * (nodes[s[k]].y - nodes[s[k - 1]].y);
                };
                std::vector<std::vector<int>> at(cols + 1, std::vector<int>(rows + 1));
                for (int i = 0; i <= cols; ++i) { at[i][0] = bottom[i]; at[i][rows] = top[i]; }
                for (int j = 0; j <= rows; ++j) { at[0][j] = left[j]; at[cols][j] = right[j]; }
                // Copies: adding points below can move the node list.
                const Node p00 = nodes[bottom.front()], p10 = nodes[bottom.back()], p01 = nodes[top.front()], p11 = nodes[top.back()];
                for (int i = 1; i < cols; ++i)
                    for (int j = 1; j < rows; ++j) {
                        // Where this point sits across each way, from the sides' own spacing, settled together.
                        double s = (double)i / cols, t = (double)j / rows;
                        for (int it = 0; it < 6; ++it) { s = (1 - t) * fb[i] + t * ft[i]; t = (1 - s) * fl[j] + s * fr[j]; }
                        double bx, by, tx, ty, lx, ly, rx, ry;
                        along(bottom, fb, s, bx, by); along(top, ft, s, tx, ty); along(left, fl, t, lx, ly); along(right, fr, t, rx, ry);
                        const double x = (1 - t) * bx + t * tx + (1 - s) * lx + s * rx - ((1 - s) * (1 - t) * p00.x + s * (1 - t) * p10.x + (1 - s) * t * p01.x + s * t * p11.x);
                        const double y = (1 - t) * by + t * ty + (1 - s) * ly + s * ry - ((1 - s) * (1 - t) * p00.y + s * (1 - t) * p10.y + (1 - s) * t * p01.y + s * t * p11.y);
                        at[i][j] = newNode(x, y);
                    }
                bool unfolded = true;
                for (int i = 0; i < cols; ++i)
                    for (int j = 0; j < rows; ++j) {
                        const std::array<int, 4> q{at[i][j], at[i + 1][j], at[i + 1][j + 1], at[i][j + 1]};
                        if (cycleArea(nodes, std::vector<int>(q.begin(), q.end())) <= 0) unfolded = false;
                        grid.push_back(q);
                    }
                double sum = 0;
                for (const auto& q : grid) sum += cycleArea(nodes, std::vector<int>(q.begin(), q.end()));
                const double area = cycleArea(nodes, poly);
                if (std::abs(sum - area) > 1e-9 * std::max(std::abs(area), 1e-300)) unfolded = false; // cells lying over others
                if (!unfolded) grid.clear(); // a face too bent for one grid goes to the chords instead
            }
            // Four corners, one pair of opposite sides equal and the other not: rows between the unequal sides, one per
            // segment of the equal ones, each row's count stepping evenly from one side's to the other's, joined row to
            // row by stripLadder. The few fans that absorb the difference spread over every row, rather than the chords'
            // fans into corners; an odd total leaves one triangle, in the last row.
            if (grid.empty() && corner.size() == 4 && (count(0) == count(2)) != (count(1) == count(3))) {
                if (count(0) == count(2)) std::rotate(corner.begin(), corner.begin() + 1, corner.end()); // the equal pair left and right
                auto run = [&](int c, bool backward) {
                    std::vector<int> s;
                    for (int k = 0; k <= count(c); ++k) s.push_back(poly[(corner[c] + k) % n]);
                    if (backward) std::reverse(s.begin(), s.end());
                    return s;
                };
                const std::vector<int> bottom = run(0, false), right = run(1, false), top = run(2, true), left = run(3, true);
                auto fractions = [&](const std::vector<int>& s) {
                    std::vector<double> f(s.size(), 0);
                    for (size_t k = 1; k < s.size(); ++k) f[k] = f[k - 1] + std::hypot(nodes[s[k]].x - nodes[s[k - 1]].x, nodes[s[k]].y - nodes[s[k - 1]].y);
                    for (double& v : f) v /= std::max(f.back(), 1e-300);
                    return f;
                };
                const std::vector<double> fb = fractions(bottom), ft = fractions(top), fl = fractions(left), fr = fractions(right);
                auto along = [&](const std::vector<int>& s, const std::vector<double>& f, double w, double& x, double& y) {
                    size_t k = 1;
                    while (k + 1 < s.size() && f[k] < w) ++k;
                    const double span = f[k] - f[k - 1], a = span > 0 ? (w - f[k - 1]) / span : 0;
                    x = nodes[s[k - 1]].x + a * (nodes[s[k]].x - nodes[s[k - 1]].x);
                    y = nodes[s[k - 1]].y + a * (nodes[s[k]].y - nodes[s[k - 1]].y);
                };
                const int rows = count(1), nb = count(0), nt = count(2);
                const Node p00 = nodes[bottom.front()], p10 = nodes[bottom.back()], p01 = nodes[top.front()], p11 = nodes[top.back()];
                std::vector<std::vector<int>> chain{bottom};
                for (int j = 1; j < rows; ++j) {
                    const double tj = (double)j / rows;
                    int cnt = (int)std::lround(nb + (nt - nb) * tj);
                    if ((cnt - nb) % 2 != 0) cnt += nt > nb ? 1 : -1;
                    cnt = std::max(cnt, 1);
                    std::vector<int> row{left[j]};
                    for (int i = 1; i < cnt; ++i) {
                        const double s = (double)i / cnt, t = (1 - s) * fl[j] + s * fr[j];
                        double bx, by, tx, ty, lx, ly, rx, ry;
                        along(bottom, fb, s, bx, by); along(top, ft, s, tx, ty); along(left, fl, t, lx, ly); along(right, fr, t, rx, ry);
                        const double x = (1 - t) * bx + t * tx + (1 - s) * lx + s * rx - ((1 - s) * (1 - t) * p00.x + s * (1 - t) * p10.x + (1 - s) * t * p01.x + s * t * p11.x);
                        const double y = (1 - t) * by + t * ty + (1 - s) * ly + s * ry - ((1 - s) * (1 - t) * p00.y + s * (1 - t) * p10.y + (1 - s) * t * p01.y + s * t * p11.y);
                        row.push_back(newNode(x, y));
                    }
                    row.push_back(right[j]);
                    chain.push_back(row);
                }
                chain.push_back(top);
                bool ok = true;
                for (size_t j = 0; j + 1 < chain.size() && ok; ++j) {
                    ok = stripLadder(nodes, chain[j], chain[j + 1], grid, j + 2 == chain.size() ? &gridTris : nullptr);
                    if (!ok && std::getenv("ANVIL_QDEBUG")) std::printf("  rows: ladder %zu of %zu failed (%zu to %zu points)\n", j, chain.size() - 1, chain[j].size(), chain[j + 1].size());
                }
                double sum = 0;
                for (const auto& q : grid) sum += cycleArea(nodes, std::vector<int>(q.begin(), q.end()));
                for (const auto& t : gridTris) sum += cycleArea(nodes, std::vector<int>(t.begin(), t.end()));
                const double area = cycleArea(nodes, poly);
                if (std::getenv("ANVIL_QDEBUG")) std::printf("  rows on %s: ok %d, area %.9g of %.9g\n", rec.id.c_str(), (int)ok, sum, area);
                if (!ok || std::abs(sum - area) > 1e-9 * std::max(std::abs(area), 1e-300)) { grid.clear(); gridTris.clear(); }
            }
        }
        if (!ring && flat && (!grid.empty() || (!convexCap && (poly.size() > 4 || !hs.empty())))) {
            // A flat face that isn't a convex cap: chords and rows of quads (quadRegion). Flat faces are their own layout.
            std::vector<std::array<int, 4>> quads = grid;
            std::vector<std::array<int, 3>> rest = gridTris;
            const bool covered = !grid.empty() || quadRegion(nodes, newNode, poly, hs, quads, rest) || !rest.empty();
            for (size_t k = before; k < nodes.size(); ++k) { // smoothing moved the new points: put them back on the surface
                nodes[k].u = nodes[k].x / g.su; nodes[k].v = nodes[k].y / g.sv;
                nodes[k].p = surf.Value(nodes[k].u, nodes[k].v);
            }
            for (const auto& q : quads) {
                // The diagonal that keeps both halves unfolded, the shorter when both do.
                auto area = [&](int a, int b, int c) { return cross2(nodes[b].x - nodes[a].x, nodes[b].y - nodes[a].y, nodes[c].x - nodes[a].x, nodes[c].y - nodes[a].y); };
                const bool firstOk = area(q[0], q[1], q[2]) > 0 && area(q[0], q[2], q[3]) > 0;
                const bool secondOk = area(q[1], q[2], q[3]) > 0 && area(q[1], q[3], q[0]) > 0;
                const double d02 = std::hypot(nodes[q[0]].x - nodes[q[2]].x, nodes[q[0]].y - nodes[q[2]].y), d13 = std::hypot(nodes[q[1]].x - nodes[q[3]].x, nodes[q[1]].y - nodes[q[3]].y);
                if (firstOk && (!secondOk || d02 <= d13)) { tris.push_back({q[0], q[1], q[2]}); tris.push_back({q[0], q[2], q[3]}); }
                else { tris.push_back({q[1], q[2], q[3]}); tris.push_back({q[1], q[3], q[0]}); }
                triCells.push_back(nextStripCell); // each quad its own cell, so its halves pair with each other
                triCells.push_back(nextStripCell++);
            }
            for (const auto& t : rest) { tris.push_back(t); triCells.push_back(-1); }
            ring = covered; // done, unless it couldn't cover the face: then as before
        }
        if (!ring) {
            for (size_t k = 0; k < hs.size(); ++k)
                if (!bridgeHole(layout, poly, hs[k], hs)) { piece.issues.push_back({Issue::Error, rec.id + ": could not connect a hole."}); return false; }
            // A fixed starting corner makes every cell of a strip pick the same diagonal.
            auto corner = std::min_element(poly.begin(), poly.end(), [&](int a, int b) {
                const Node& p = layout[a]; const Node& q = layout[b];
                if (std::abs(p.x - q.x) > 1e-9) return p.x < q.x;
                return p.y < q.y;
            });
            if (hs.empty()) std::rotate(poly.begin(), corner, poly.end());
            // A flat convex outline, like a cylinder's cap, gets straight strips joining opposite sides: the fewest triangles
            // and no new vertices, as clipping gives, but all quads instead of an uneven zigzag. Corners in a straight
            // line would make slivers, so those stay with the clipper. In the simple mode only a whole face: a cell its
            // lines cut out is one polygon as it is, so a ring of 16 round 8 is 8 five-sided cells, not a quad and a
            // triangle each.
            bool convex = hs.empty() && grids[fi].type == Surf::Plane && poly.size() >= 5 && !(simple && outers.size() > 1);
            const int count = (int)poly.size();
            for (int k = 0; k < count && convex; ++k) {
                const Node& p = layout[poly[k]]; const Node& q = layout[poly[(k + 1) % count]]; const Node& r = layout[poly[(k + 2) % count]];
                if (cross2(q.x - p.x, q.y - p.y, r.x - q.x, r.y - q.y) <= 1e-12) convex = false;
            }
            if (convex) {
                int low = 0, high = count - 1;
                // In the simple mode the strips never end in a triangle: the last five points stay one polygon, as the
                // user drew a hex pocket's wall with one point on its side (a pentagon, not a quad and a triangle).
                for (; high - low >= 3 && !(simple && high - low == 4); ++low, --high) {
                    tris.push_back({poly[low], poly[low + 1], poly[high - 1]});
                    tris.push_back({poly[low], poly[high - 1], poly[high]});
                    // Each quad is its own "cell", so its two triangles pair with each other and not with a neighbor's.
                    triCells.push_back(nextStripCell);
                    triCells.push_back(nextStripCell++);
                }
                if (high - low == 4) { // only in the simple mode: one cell, which buildQuads makes one polygon
                    for (int k = 1; k <= 3; ++k) { tris.push_back({poly[low], poly[low + k], poly[low + k + 1]}); triCells.push_back(nextStripCell); }
                    ++nextStripCell;
                }
                if (high - low == 2) { tris.push_back({poly[low], poly[low + 1], poly[high]}); triCells.push_back(-1); }
            } else if (!earClip(layout, poly, tris)) { piece.issues.push_back({Issue::Error, rec.id + ": triangulation failed."}); return false; }
        }
        if (mirrored) for (size_t t = first; t < tris.size(); ++t) std::swap(tris[t][1], tris[t][2]);
        triCells.resize(tris.size(), ring ? -1 : (int)i);
    }

    // Clipping can leave a zero-area triangle over three points in a line, which makes its long edge
    // appear four times. Splitting the neighbor at the middle point removes the sliver and keeps the mesh closed.
    for (int guard = 0; guard < 500; ++guard) {
        bool changed = false;
        for (size_t i = 0; i < tris.size() && !changed; ++i) {
            const auto t = tris[i];
            const Node& a = nodes[t[0]]; const Node& b = nodes[t[1]]; const Node& c = nodes[t[2]];
            // A triangle can be fine in surface space and still be a line in 3D: near a pole, every
            // surface copy of the pole is one 3D point. So both spaces are checked.
            bool flatSliver = std::abs(cross2(b.x - a.x, b.y - a.y, c.x - a.x, c.y - a.y)) <= 1e-12;
            double ab = a.p.SquareDistance(b.p), bc = b.p.SquareDistance(c.p), ca = c.p.SquareDistance(a.p);
            bool collapsed = ab < 1e-18 || bc < 1e-18 || ca < 1e-18; // already dropped later, nothing to split
            bool sliver3d = !collapsed && gp_Vec(a.p, b.p).Crossed(gp_Vec(a.p, c.p)).Magnitude() < 1e-12;
            if (!flatSliver && !sliver3d) continue;
            double best = -1;
            int mid = 0;
            for (int k = 0; k < 3; ++k) { // the corner opposite the longest side is the middle point
                const Node& p = nodes[t[(k + 1) % 3]]; const Node& q = nodes[t[(k + 2) % 3]];
                double len = sliver3d ? p.p.Distance(q.p) : std::hypot(p.x - q.x, p.y - q.y);
                if (len > best) { best = len; mid = k; }
            }
            int m0 = t[mid], x = t[(mid + 1) % 3], y = t[(mid + 2) % 3];
            for (size_t j = 0; j < tris.size() && !changed; ++j) {
                if (j == i) continue;
                for (int k = 0; k < 3; ++k) {
                    if (tris[j][k] != y || tris[j][(k + 1) % 3] != x) continue;
                    int far = tris[j][(k + 2) % 3];
                    tris[j] = {y, m0, far};
                    tris.push_back({m0, x, far});
                    triCells.push_back(triCells[j]);
                    tris.erase(tris.begin() + i);
                    triCells.erase(triCells.begin() + i);
                    changed = true;
                    break;
                }
            }
        }
        if (!changed) break;
    }

    double uMid = 0, vMid = 0;
    for (const Node& n : nodes) { uMid += n.u; vMid += n.v; }
    uMid /= nodes.size(); vMid /= nodes.size();
    bool flip = rec.face.Orientation() == TopAbs_REVERSED;
    auto normalAt = [&](const Node& n) {
        gp_Pnt p; gp_Vec du, dv;
        double u = n.u, v = n.v;
        for (int tries = 0; tries < 4; ++tries) {
            surf.D1(u, v, p, du, dv);
            gp_Vec c = du.Crossed(dv);
            if (c.Magnitude() > 1e-9) { c.Normalize(); if (flip) c.Reverse(); return gp_Dir(c); }
            v += (vMid - v) * 0.1; // cone tip: read the normal just below it
            u += (uMid - u) * 0.1;
        }
        return gp_Dir(0, 0, 1);
    };

    // Drop triangles that collapse in 3D (the cone tip). Winding is one decision for the whole face:
    // every triangle is counter-clockwise in surface space, so they must all flip together. Deciding
    // per triangle goes wrong on thin triangles, whose chord normal can point away from the surface.
    std::vector<std::array<int, 3>> kept;
    std::vector<int> keptCells;
    double agreement = 0;
    for (size_t ti = 0; ti < tris.size(); ++ti) {
        const auto& t = tris[ti];
        gp_Vec e1(nodes[t[0]].p, nodes[t[1]].p), e2(nodes[t[0]].p, nodes[t[2]].p);
        gp_Vec c = e1.Crossed(e2);
        // Only triangles with two corners at one point vanish (the cone tip, sphere poles). Three
        // distinct points in a line must stay, or the edges they cover would open a crack.
        const gp_Pnt& p0 = nodes[t[0]].p; const gp_Pnt& p1 = nodes[t[1]].p; const gp_Pnt& p2 = nodes[t[2]].p;
        if (p0.SquareDistance(p1) < 1e-18 || p1.SquareDistance(p2) < 1e-18 || p2.SquareDistance(p0) < 1e-18) continue;
        Node mid{(nodes[t[0]].x + nodes[t[1]].x + nodes[t[2]].x) / 3, (nodes[t[0]].y + nodes[t[1]].y + nodes[t[2]].y) / 3,
                 (nodes[t[0]].u + nodes[t[1]].u + nodes[t[2]].u) / 3, (nodes[t[0]].v + nodes[t[1]].v + nodes[t[2]].v) / 3, {}, false};
        agreement += c.Dot(gp_Vec(normalAt(mid)));
        kept.push_back(t);
        keptCells.push_back(triCells[ti]);
    }
    if (kept.empty()) { piece.issues.push_back({Issue::Error, rec.id + ": no triangles were produced."}); return false; }
    if (agreement < 0) for (auto& t : kept) std::swap(t[1], t[2]);

    // Islands: triangles connected through nodes, except across drawn seams.
    std::vector<int> parent(kept.size());
    std::iota(parent.begin(), parent.end(), 0);
    auto find = [&](int a) { while (parent[a] != a) a = parent[a] = parent[parent[a]]; return a; };
    std::vector<char> onCut(nodes.size(), 0);
    for (size_t n = 0; n < nodes.size(); ++n)
        for (double c : g.cuts) if (std::abs(nodes[n].u - c) < 1e-7) onCut[n] = 1;
    std::map<int, int> firstTri;
    auto binOf = [&](const std::array<int, 3>& t) {
        double u = (nodes[t[0]].u + nodes[t[1]].u + nodes[t[2]].u) / 3;
        int b = 0;
        for (double c : g.cuts) if (u > c) ++b;
        if (g.equatorCut && (nodes[t[0]].v + nodes[t[1]].v + nodes[t[2]].v) > 0) b += 1000;
        return b;
    };
    std::map<std::pair<int, int>, int> seen;
    for (size_t i = 0; i < kept.size(); ++i)
        for (int n : kept[i]) {
            auto key = std::make_pair(n, binOf(kept[i]));
            auto it = seen.find(key);
            if (it == seen.end()) seen[key] = (int)i;
            else parent[find((int)i)] = find(it->second);
        }

    std::map<int, int> islandOf;
    int firstVert = (int)piece.verts.size();
    (void)firstVert;
    for (size_t i = 0; i < kept.size(); ++i) {
        int root = find((int)i);
        if (!islandOf.count(root)) {
            Island is;
            is.face = fi;
            is.id = rec.id;
            piece.islands.push_back(is);
            islandOf[root] = (int)piece.islands.size() - 1;
        }
    }
    if (islandOf.size() > 1) {
        int k = 1;
        std::vector<int> order;
        for (const auto& [root, isl] : islandOf) order.push_back(isl);
        std::sort(order.begin(), order.end());
        for (int isl : order) piece.islands[isl].id = rec.id + "#" + std::to_string(k++);
    }

    std::map<std::pair<int, int>, uint32_t> vertOf;
    for (size_t i = 0; i < kept.size(); ++i) {
        int isl = islandOf[find((int)i)];
        for (int k = 0; k < 3; ++k) {
            int n = kept[i][k];
            auto key = std::make_pair(n, isl);
            auto it = vertOf.find(key);
            uint32_t vi;
            if (it == vertOf.end()) {
                Vert v{};
                gp_Pnt p = nodes[n].p;
                v.p[0] = p.X(); v.p[1] = p.Y(); v.p[2] = p.Z();
                gp_Dir nrm = normalAt(nodes[n]);
                v.n[0] = nrm.X(); v.n[1] = nrm.Y(); v.n[2] = nrm.Z();
                flatten(nodes[n], v.flat[0], v.flat[1]);
                vi = (uint32_t)piece.verts.size();
                piece.verts.push_back(v);
                vertOf[key] = vi;
            } else vi = it->second;
            piece.idx.push_back(vi);
        }
        piece.triFace.push_back(fi);
        piece.triIsland.push_back(isl);
        piece.triCell.push_back(keptCells[i]);
    }
    return true;
}

void transformIsland(GameMesh& m, int isl, double cosA, double sinA, double tx, double ty, bool mirror) {
    std::set<uint32_t> vs;
    for (size_t t = 0; t < m.triIsland.size(); ++t)
        if (m.triIsland[t] == isl) for (int k = 0; k < 3; ++k) vs.insert(m.idx[t * 3 + k]);
    for (uint32_t v : vs) {
        double x = m.verts[v].flat[0] * (mirror ? -1 : 1), y = m.verts[v].flat[1];
        m.verts[v].flat[0] = cosA * x - sinA * y + tx;
        m.verts[v].flat[1] = sinA * x + cosA * y + ty;
    }
}

double triArea2(const double* a, const double* b, const double* c) { return cross2(b[0] - a[0], b[1] - a[1], c[0] - a[0], c[1] - a[1]); }

// How far a triangle's UV edge lengths are from its real lengths at the target density.
// Lengths are used because area ratios blow up on thin triangles that are perfectly fine.
double triLengthError(const Vert& a, const Vert& b, const Vert& c, int atlas, double ppm) {
    const Vert* v[3] = {&a, &b, &c};
    double worst = 0;
    for (int i = 0; i < 3; ++i) {
        const Vert& p = *v[i]; const Vert& q = *v[(i + 1) % 3];
        double l3 = std::sqrt((p.p[0] - q.p[0]) * (p.p[0] - q.p[0]) + (p.p[1] - q.p[1]) * (p.p[1] - q.p[1]) + (p.p[2] - q.p[2]) * (p.p[2] - q.p[2]));
        if (l3 < 1e-4) continue;
        double lu = std::hypot(p.uv[0] - q.uv[0], p.uv[1] - q.uv[1]) * atlas / ppm;
        worst = std::max(worst, std::abs(lu / l3 - 1.0));
    }
    return worst;
}

bool triOverlap(const double* tri[3], const double* other[3]) {
    auto sep = [](const double* const* A, const double* const* B) {
        for (int i = 0; i < 3; ++i) {
            const double* p = A[i]; const double* q = A[(i + 1) % 3];
            double nx = q[1] - p[1], ny = p[0] - q[0], len = std::hypot(nx, ny);
            if (len < 1e-12) continue;
            nx /= len; ny /= len;
            double a0 = 1e300, a1 = -1e300, b0 = 1e300, b1 = -1e300;
            for (int k = 0; k < 3; ++k) {
                double d = A[k][0] * nx + A[k][1] * ny; a0 = std::min(a0, d); a1 = std::max(a1, d);
                d = B[k][0] * nx + B[k][1] * ny; b0 = std::min(b0, d); b1 = std::max(b1, d);
            }
            if (a1 <= b0 + 1e-6 || b1 <= a0 + 1e-6) return true;
        }
        return false;
    };
    return !sep(tri, other) && !sep(other, tri);
}

// Merges triangle pairs into quads. Pairs from one grid cell go first, since those are the real
// quads of a wall or ring. Other pairs only merge if they make a well-shaped, flat, unfolded quad.
void Builder::buildQuads() {
    struct Candidate { double score; int t1, t2; uint32_t q[4]; };
    std::vector<Candidate> cands;
    std::map<std::pair<uint32_t, uint32_t>, int> directed;
    const int nt = (int)m.idx.size() / 3;
    for (int t = 0; t < nt; ++t)
        for (int k = 0; k < 3; ++k) directed[{m.idx[t * 3 + k], m.idx[t * 3 + (k + 1) % 3]}] = t;
    auto normalOf = [&](int t) {
        const Vert& a = m.verts[m.idx[t * 3]]; const Vert& b = m.verts[m.idx[t * 3 + 1]]; const Vert& c = m.verts[m.idx[t * 3 + 2]];
        gp_Vec n = gp_Vec(b.p[0] - a.p[0], b.p[1] - a.p[1], b.p[2] - a.p[2]).Crossed(gp_Vec(c.p[0] - a.p[0], c.p[1] - a.p[1], c.p[2] - a.p[2]));
        return n;
    };
    for (int t = 0; t < nt; ++t)
        for (int k = 0; k < 3; ++k) {
            uint32_t a = m.idx[t * 3 + k], b = m.idx[t * 3 + (k + 1) % 3], c = m.idx[t * 3 + (k + 2) % 3];
            auto it = directed.find({b, a});
            if (it == directed.end() || it->second <= t) continue;
            int o = it->second;
            if (m.triFace[o] != m.triFace[t] || m.triIsland[o] != m.triIsland[t]) continue;
            uint32_t d = m.idx[o * 3];
            for (int q = 0; q < 3; ++q) if (m.idx[o * 3 + q] != a && m.idx[o * 3 + q] != b) d = m.idx[o * 3 + q];
            uint32_t quad[4] = {a, d, b, c};
            // Angles are measured in 3D, and the quad must stay convex in the UV layout.
            bool convex = true, collapsed = false;
            double worst = 0;
            for (int q = 0; q < 4; ++q) {
                const Vert& p = m.verts[quad[(q + 3) % 4]]; const Vert& v = m.verts[quad[q]]; const Vert& n = m.verts[quad[(q + 1) % 4]];
                if (cross2(v.flat[0] - p.flat[0], v.flat[1] - p.flat[1], n.flat[0] - v.flat[0], n.flat[1] - v.flat[1]) <= 1e-12) convex = false;
                gp_Vec e1(p.p[0] - v.p[0], p.p[1] - v.p[1], p.p[2] - v.p[2]), e2(n.p[0] - v.p[0], n.p[1] - v.p[1], n.p[2] - v.p[2]);
                if (e1.Magnitude() < 1e-9 || e2.Magnitude() < 1e-9) { collapsed = true; break; }
                worst = std::max(worst, std::abs(e1.Angle(e2) - kPi / 2));
            }
            bool sameCell = m.triCell[t] >= 0 && m.triCell[t] == m.triCell[o];
            // A quad the face's mesher made on purpose stays one even where a corner bends a little past straight, as
            // along a hole's arc: two triangles wound the same way always make a simple quad. Other pairs must be convex,
            // and none may have two corners at one point, like a cone's tip.
            if (collapsed || (!convex && !sameCell)) continue;
            gp_Vec n1 = normalOf(t), n2 = normalOf(o);
            double bend = n1.Magnitude() > 1e-14 && n2.Magnitude() > 1e-14 ? n1.Angle(n2) : kPi;
            if (!sameCell && (bend > 20.0 * kPi / 180 || worst > 70.0 * kPi / 180)) continue;
            Candidate cand{(sameCell ? 10.0 : 0.0) - worst - bend, t, o, {quad[0], quad[1], quad[2], quad[3]}};
            cands.push_back(cand);
        }
    std::stable_sort(cands.begin(), cands.end(), [](const Candidate& x, const Candidate& y) { return x.score > y.score; });
    std::vector<char> used(nt, 0);
    // A cell the face's mesher left whole, bounded by its lines and outline, is one polygon: its triangles were only
    // there to draw it. Splitting a five- or six-sided cell into quads and a triangle meant guessing an edge flow the
    // user then has to dissolve; as an n-gon they choose it. Only a cell whose outline is one simple loop.
    {
        std::map<std::array<int, 3>, std::vector<int>> cells; // face, island, cell -> its triangles
        for (int t = 0; t < nt; ++t) if (m.triCell[t] >= 0) cells[{m.triFace[t], m.triIsland[t], m.triCell[t]}].push_back(t);
        for (const auto& [key, ts] : cells) {
            if (ts.size() < 3) continue; // two triangles are a quad, paired below
            std::map<uint32_t, uint32_t> next;
            std::set<std::pair<uint32_t, uint32_t>> inside;
            for (int t : ts) for (int k = 0; k < 3; ++k) inside.insert({m.idx[t * 3 + k], m.idx[t * 3 + (k + 1) % 3]});
            bool oneLoop = true;
            for (const auto& [a, b] : inside) {
                if (inside.count({b, a})) continue;
                if (next.count(a)) oneLoop = false; // a point the outline passes twice: not one polygon
                next[a] = b;
            }
            if (!oneLoop || next.size() < 3) continue;
            std::vector<uint32_t> loop{next.begin()->first};
            while (loop.size() <= next.size()) {
                auto it = next.find(loop.back());
                if (it == next.end()) { oneLoop = false; break; }
                if (it->second == loop.front()) break;
                loop.push_back(it->second);
            }
            if (!oneLoop || loop.size() != next.size() || (int)loop.size() != (int)ts.size() + 2) continue; // holes or pieces
            Poly p;
            p.v = loop;
            p.n = (int)loop.size();
            p.face = key[0];
            m.polys.push_back(p);
            for (int t : ts) used[t] = 1;
        }
    }
    for (const Candidate& c : cands) {
        if (used[c.t1] || used[c.t2]) continue;
        used[c.t1] = used[c.t2] = 1;
        Poly p;
        p.v.assign(c.q, c.q + 4);
        p.n = 4;
        p.face = m.triFace[c.t1];
        m.polys.push_back(p);
    }
    for (int t = 0; t < nt; ++t) {
        if (used[t]) continue;
        Poly p;
        p.v.assign(m.idx.begin() + t * 3, m.idx.begin() + t * 3 + 3);
        p.n = 3;
        p.face = m.triFace[t];
        m.polys.push_back(p);
    }
    // Grouped by face, in the build's face order: quads are paired best first, and twin faces (mirrored walls) tie, so
    // which came first changed from run to run. Each face's own polygons keep their order.
    std::stable_sort(m.polys.begin(), m.polys.end(), [](const Poly& a, const Poly& b) { return a.face < b.face; });
}

// Two faces can pick the same triangle over a short stretch of their shared curve, or the same
// diagonal on a thin lens, so an edge ends up used four times. Flipping that edge inside one face
// separates them. Only flips that keep both triangles unfolded in the UV layout are allowed.
void Builder::removePockets() {
    const int nt = (int)m.idx.size() / 3;
    // Vertices at one place are one point.
    std::map<std::array<long long, 3>, int> ids;
    std::vector<int> pointOf(m.verts.size());
    for (size_t v = 0; v < m.verts.size(); ++v) {
        const double* p = m.verts[v].p;
        pointOf[v] = ids.insert({{std::llround(p[0] * 1e6), std::llround(p[1] * 1e6), std::llround(p[2] * 1e6)}, (int)ids.size()}).first->second;
    }
    auto at = [&](int t, int k) { return pointOf[m.idx[t * 3 + k]]; };
    using Edge = std::pair<int, int>;
    auto edgeOf = [](int a, int b) { return Edge{std::min(a, b), std::max(a, b)}; };
    std::map<Edge, std::vector<int>> use; // each edge's triangles, in order
    std::vector<std::vector<int>> trisOf(ids.size());
    for (int t = 0; t < nt; ++t) {
        const int a = at(t, 0), b = at(t, 1), c = at(t, 2);
        for (int p : {a, b, c}) trisOf[p].push_back(t);
        if (a == b || b == c || c == a) continue;
        for (const Edge& e : {edgeOf(a, b), edgeOf(b, c), edgeOf(c, a)}) use[e].push_back(t);
    }
    std::vector<Edge> crowded;
    for (const auto& [edge, tris] : use) if (tris.size() > 2) crowded.push_back(edge);
    if (crowded.empty()) return;
    // Edges are tried in the order the triangles first name their points, which a flip changes only for its own four.
    std::vector<int> first(ids.size());
    auto findFirst = [&](int p) {
        first[p] = INT_MAX;
        for (int t : trisOf[p]) for (int k = 0; k < 3; ++k) if (at(t, k) == p) first[p] = std::min(first[p], t * 3 + k);
    };
    for (int p = 0; p < (int)first.size(); ++p) findFirst(p);
    auto replace = [](std::vector<int>& tris, int from, int to) { *std::find(tris.begin(), tris.end(), from) = to; std::sort(tris.begin(), tris.end()); };
    auto flip = [&](const Edge& edge) {
        std::vector<int>& tris = use[edge];
        for (size_t i = 0; i < tris.size(); ++i)
            for (size_t j = i + 1; j < tris.size(); ++j) {
                const int t1 = tris[i], t2 = tris[j];
                if (m.triIsland[t1] != m.triIsland[t2]) continue;
                // Rotate so t1 = (a, b, c) and t2 = (b, a, d), sharing real vertices, not just positions.
                int k1 = -1, k2 = -1;
                for (int p = 0; p < 3; ++p)
                    for (int q = 0; q < 3; ++q)
                        if (m.idx[t1 * 3 + p] == m.idx[t2 * 3 + (q + 1) % 3] && m.idx[t1 * 3 + (p + 1) % 3] == m.idx[t2 * 3 + q] &&
                            edgeOf(at(t1, p), at(t1, (p + 1) % 3)) == edge) { k1 = p; k2 = q; }
                if (k1 < 0) continue;
                const uint32_t a = m.idx[t1 * 3 + k1], b = m.idx[t1 * 3 + (k1 + 1) % 3], c = m.idx[t1 * 3 + (k1 + 2) % 3], d = m.idx[t2 * 3 + (k2 + 2) % 3];
                const int pa = pointOf[a], pb = pointOf[b], pc = pointOf[c], pd = pointOf[d];
                if (pc == pd || use.count(edgeOf(pc, pd))) continue; // the new edge must be free
                double s = triArea2(m.verts[a].flat, m.verts[b].flat, m.verts[c].flat) + triArea2(m.verts[b].flat, m.verts[a].flat, m.verts[d].flat);
                double n1 = triArea2(m.verts[c].flat, m.verts[a].flat, m.verts[d].flat), n2 = triArea2(m.verts[d].flat, m.verts[b].flat, m.verts[c].flat);
                // Neither new triangle folded or empty, as a share of the two together: an absolute limit refused
                // sound flips between points a millimetre or two apart (tests/parts/pocket_between_close_points.anv).
                if (s == 0 || n1 / s <= 1e-9 || n2 / s <= 1e-9) continue;
                m.idx[t1 * 3] = c; m.idx[t1 * 3 + 1] = a; m.idx[t1 * 3 + 2] = d;
                m.idx[t2 * 3] = d; m.idx[t2 * 3 + 1] = b; m.idx[t2 * 3 + 2] = c;
                tris.erase(tris.begin() + j);
                tris.erase(tris.begin() + i);
                replace(use[edgeOf(pb, pc)], t1, t2);
                replace(use[edgeOf(pa, pd)], t2, t1);
                use[edgeOf(pc, pd)] = {std::min(t1, t2), std::max(t1, t2)};
                std::erase(trisOf[pa], t2);
                std::erase(trisOf[pb], t1);
                trisOf[pc].push_back(t2);
                trisOf[pd].push_back(t1);
                for (int p : {pa, pb, pc, pd}) findFirst(p);
                return true;
            }
        return false;
    };
    auto rank = [&](const Edge& e) { return edgeOf(first[e.first], first[e.second]); };
    for (bool flipped = true; flipped;) { // ends: each flip takes two uses off a crowded edge and only makes an edge that was free
        std::sort(crowded.begin(), crowded.end(), [&](const Edge& x, const Edge& y) { return rank(x) < rank(y); });
        flipped = false;
        for (size_t i = 0; i < crowded.size() && !flipped; ++i) {
            flipped = flip(crowded[i]);
            if (flipped && use[crowded[i]].size() <= 2) crowded.erase(crowded.begin() + i);
        }
    }
}

// How far two overlapping triangles would have to move apart: the smallest push along any edge normal.
double overlapDepth(const double* const* A, const double* const* B) {
    double best = 1e300;
    auto axes = [&](const double* const* T) {
        for (int i = 0; i < 3; ++i) {
            const double* p = T[i]; const double* q = T[(i + 1) % 3];
            double nx = q[1] - p[1], ny = p[0] - q[0], len = std::hypot(nx, ny);
            if (len < 1e-12) continue;
            nx /= len; ny /= len;
            double a0 = 1e300, a1 = -1e300, b0 = 1e300, b1 = -1e300;
            for (int k = 0; k < 3; ++k) {
                double d = A[k][0] * nx + A[k][1] * ny; a0 = std::min(a0, d); a1 = std::max(a1, d);
                d = B[k][0] * nx + B[k][1] * ny; b0 = std::min(b0, d); b1 = std::max(b1, d);
            }
            best = std::min(best, std::min(a1 - b0, b1 - a0));
        }
    };
    axes(A);
    axes(B);
    return best;
}

// UVs must wind like the mesh, otherwise textures would appear mirrored.
// Runs before hinges, because neighbors only unfold side by side when both wind the same way.
void Builder::orientIslands() {
    std::vector<double> signedArea(m.islands.size(), 0.0);
    for (size_t t = 0; t < m.triIsland.size(); ++t) {
        const Vert& a = m.verts[m.idx[t * 3]]; const Vert& b = m.verts[m.idx[t * 3 + 1]]; const Vert& c = m.verts[m.idx[t * 3 + 2]];
        signedArea[m.triIsland[t]] += triArea2(a.flat, b.flat, c.flat);
    }
    for (size_t i = 0; i < m.islands.size(); ++i)
        if (signedArea[i] < 0) transformIsland(m, (int)i, 1, 0, 0, 0, true);
}

// Doubly curved islands can't flatten exactly, so as-rigid-as-possible iterations spread the
// stretch evenly. The result is only kept if it improves the island and doesn't fold it.
void Builder::relaxCurved() {
    auto errorOf = [&](const std::vector<int>& tris, double& worst, double& mean) {
        worst = 0; mean = 0;
        int n = 0;
        for (int t : tris)
            for (int e = 0; e < 3; ++e) {
                const Vert& p = m.verts[m.idx[t * 3 + e]]; const Vert& q = m.verts[m.idx[t * 3 + (e + 1) % 3]];
                double l3 = std::sqrt((p.p[0] - q.p[0]) * (p.p[0] - q.p[0]) + (p.p[1] - q.p[1]) * (p.p[1] - q.p[1]) + (p.p[2] - q.p[2]) * (p.p[2] - q.p[2]));
                if (l3 < 1e-4) continue;
                double err = std::abs(std::hypot(p.flat[0] - q.flat[0], p.flat[1] - q.flat[1]) / l3 - 1.0);
                worst = std::max(worst, err); mean += err; ++n;
            }
        if (n) mean /= n;
    };
    // Each island only reads and writes its own vertices, so they're relaxed side by side on every core, each to the
    // same result as alone. Their triangles are gathered once rather than by a pass over the mesh for each.
    std::vector<std::vector<int>> trisOf(m.islands.size());
    for (int t = 0; t < (int)m.triIsland.size(); ++t)
        if (m.triIsland[t] >= 0 && m.triIsland[t] < (int)trisOf.size()) trisOf[m.triIsland[t]].push_back(t);
    std::vector<int> todo;
    for (int isl = 0; isl < (int)m.islands.size(); ++isl) if (!grids[m.islands[isl].face].developable) todo.push_back(isl);
    auto relaxIsland = [&](int isl) {
        const std::vector<int>& tris = trisOf[isl];
        std::map<uint32_t, int> vid;
        std::vector<uint32_t> vlist;
        // On a sphere, pole and meridian copies of a point stay together, so each hemisphere stays a disc.
        bool weld = grids[m.islands[isl].face].sphere;
        std::map<std::array<long long, 3>, int> byPos;
        std::vector<std::vector<uint32_t>> members;
        for (int t : tris) {
            for (int k = 0; k < 3; ++k) {
                uint32_t v = m.idx[t * 3 + k];
                if (vid.count(v)) continue;
                const Vert& vv = m.verts[v];
                std::array<long long, 3> key{std::llround(vv.p[0] * 1e7), std::llround(vv.p[1] * 1e7), std::llround(vv.p[2] * 1e7)};
                auto it = weld ? byPos.find(key) : byPos.end();
                if (it != byPos.end()) { vid[v] = it->second; members[it->second].push_back(v); continue; }
                int id = (int)vlist.size();
                vid[v] = id;
                vlist.push_back(v);
                members.push_back({v});
                if (weld) byPos[key] = id;
            }
        }
        const int nv = (int)vlist.size();
        if (nv < 4) return;
        struct T { int v[3]; double x[3][2]; double cot[3]; };
        std::vector<T> ts;
        std::vector<std::map<int, double>> L(nv);
        for (int t : tris) {
            T tr;
            gp_Pnt p[3];
            for (int k = 0; k < 3; ++k) {
                const Vert& v = m.verts[m.idx[t * 3 + k]];
                tr.v[k] = vid[m.idx[t * 3 + k]];
                p[k] = gp_Pnt(v.p[0], v.p[1], v.p[2]);
            }
            gp_Vec e1(p[0], p[1]), e2(p[0], p[2]);
            double len = e1.Magnitude();
            if (len < 1e-12) continue;
            gp_Vec ux = e1 / len;
            double px = e2.Dot(ux), py = e2.Crossed(ux).Magnitude();
            tr.x[0][0] = 0; tr.x[0][1] = 0; tr.x[1][0] = len; tr.x[1][1] = 0; tr.x[2][0] = px; tr.x[2][1] = py;
            for (int k = 0; k < 3; ++k) {
                const double* o = tr.x[k]; const double* a = tr.x[(k + 1) % 3]; const double* b = tr.x[(k + 2) % 3];
                double ax = a[0] - o[0], ay = a[1] - o[1], bx = b[0] - o[0], by = b[1] - o[1];
                double cr = std::abs(cross2(ax, ay, bx, by));
                tr.cot[k] = std::max(cr > 1e-14 ? (ax * bx + ay * by) / cr : 0.0, 1e-3); // weight of the opposite edge
                int i = tr.v[(k + 1) % 3], j = tr.v[(k + 2) % 3];
                L[i][j] += tr.cot[k]; L[j][i] += tr.cot[k];
            }
            ts.push_back(tr);
        }
        std::vector<double> diag(nv, 0.0);
        for (int i = 0; i < nv; ++i) for (const auto& [j, w] : L[i]) diag[i] += w;
        // The same weights in flat rows, in the map's order so the sums come out to the bit, without the pinned vertex
        // 0, whose weight in each row is kept apart (toPinned). The solver below reads these thousands of times, and
        // walking maps was most of the mesher's time on swept parts.
        std::vector<int> rowStart(nv + 1, 0), col;
        std::vector<double> val, toPinned(nv, 0.0);
        for (int i = 0; i < nv; ++i) {
            rowStart[i] = (int)col.size();
            for (const auto& [j, w] : L[i]) {
                if (j == 0) toPinned[i] = w;
                else { col.push_back(j); val.push_back(w); }
            }
        }
        rowStart[nv] = (int)col.size();

        // Only this island's flat coordinates change, so only they are kept to put back.
        std::vector<std::array<double, 2>> backup;
        for (const auto& group : members) for (uint32_t v : group) backup.push_back({m.verts[v].flat[0], m.verts[v].flat[1]});
        double worst0, mean0;
        errorOf(tris, worst0, mean0);
        std::vector<double> ux(nv), uy(nv);
        for (int i = 0; i < nv; ++i) { ux[i] = m.verts[vlist[i]].flat[0]; uy[i] = m.verts[vlist[i]].flat[1]; }

        auto solve = [&](std::vector<double>& x, const std::vector<double>& b) { // conjugate gradient, vertex 0 pinned
            auto mul = [&](const std::vector<double>& v, std::vector<double>& o) {
                o[0] = 0;
                for (int i = 1; i < nv; ++i) {
                    double s = diag[i] * v[i];
                    for (int k = rowStart[i]; k < rowStart[i + 1]; ++k) s -= val[k] * v[col[k]];
                    o[i] = s;
                }
            };
            std::vector<double> r(nv), p, Ap(nv);
            mul(x, Ap);
            for (int i = 1; i < nv; ++i) {
                double s = b[i];
                if (toPinned[i] != 0) s += toPinned[i] * x[0];
                r[i] = s - Ap[i];
            }
            r[0] = 0;
            p = r;
            double rr = 0;
            for (double a : r) rr += a * a;
            for (int it = 0; it < 80 && rr > 1e-18; ++it) {
                mul(p, Ap);
                double d = 0;
                for (int i = 1; i < nv; ++i) d += p[i] * Ap[i];
                if (std::abs(d) < 1e-20) break;
                double alpha = rr / d, rr2 = 0;
                for (int i = 1; i < nv; ++i) { x[i] += alpha * p[i]; r[i] -= alpha * Ap[i]; rr2 += r[i] * r[i]; }
                double beta = rr2 / rr;
                for (int i = 1; i < nv; ++i) p[i] = r[i] + beta * p[i];
                rr = rr2;
            }
        };
        for (int iter = 0; iter < 20; ++iter) {
            std::vector<double> bx(nv, 0.0), by(nv, 0.0);
            for (const T& tr : ts) {
                double a = 0, b = 0, c = 0, d = 0;
                for (int k = 0; k < 3; ++k) {
                    int i = (k + 1) % 3, j = (k + 2) % 3;
                    double eu = ux[tr.v[i]] - ux[tr.v[j]], ev = uy[tr.v[i]] - uy[tr.v[j]];
                    double ex = tr.x[i][0] - tr.x[j][0], ey = tr.x[i][1] - tr.x[j][1];
                    a += tr.cot[k] * eu * ex; b += tr.cot[k] * eu * ey; c += tr.cot[k] * ev * ex; d += tr.cot[k] * ev * ey;
                }
                double th = std::atan2(c - b, a + d), cs = std::cos(th), sn = std::sin(th);
                for (int k = 0; k < 3; ++k) {
                    int i = (k + 1) % 3, j = (k + 2) % 3;
                    double ex = tr.x[i][0] - tr.x[j][0], ey = tr.x[i][1] - tr.x[j][1];
                    double rx = tr.cot[k] * (cs * ex - sn * ey), ry = tr.cot[k] * (sn * ex + cs * ey);
                    bx[tr.v[i]] += rx; by[tr.v[i]] += ry;
                    bx[tr.v[j]] -= rx; by[tr.v[j]] -= ry;
                }
            }
            solve(ux, bx);
            solve(uy, by);
        }
        for (int i = 0; i < nv; ++i) for (uint32_t v : members[i]) { m.verts[v].flat[0] = ux[i]; m.verts[v].flat[1] = uy[i]; }
        double worst1, mean1;
        errorOf(tris, worst1, mean1);
        bool good = mean1 < mean0 && std::isfinite(worst1);
        for (int t : tris) {
            if (!good) break;
            const Vert& a = m.verts[m.idx[t * 3]]; const Vert& b = m.verts[m.idx[t * 3 + 1]]; const Vert& c = m.verts[m.idx[t * 3 + 2]];
            if (triArea2(a.flat, b.flat, c.flat) < -1e-9) good = false;
        }
        // Any two triangles overlapping? Only pairs whose boxes overlap can, since triOverlap needs them to cross by more
        // than a hair, so the triangles are swept in order of their left side instead of trying every pair.
        if (good) {
            struct Box { double x0, x1, y0, y1; int t; };
            std::vector<Box> boxes;
            for (int t : tris) {
                Box bx{1e300, -1e300, 1e300, -1e300, t};
                for (int k = 0; k < 3; ++k) {
                    const double* f = m.verts[m.idx[t * 3 + k]].flat;
                    bx.x0 = std::min(bx.x0, f[0]); bx.x1 = std::max(bx.x1, f[0]); bx.y0 = std::min(bx.y0, f[1]); bx.y1 = std::max(bx.y1, f[1]);
                }
                boxes.push_back(bx);
            }
            std::sort(boxes.begin(), boxes.end(), [](const Box& a, const Box& b) { return a.x0 < b.x0 || (a.x0 == b.x0 && a.t < b.t); });
            for (size_t x = 0; x < boxes.size() && good; ++x) {
                const int t = boxes[x].t;
                const double* A[3] = {m.verts[m.idx[t * 3]].flat, m.verts[m.idx[t * 3 + 1]].flat, m.verts[m.idx[t * 3 + 2]].flat};
                for (size_t y = x + 1; y < boxes.size() && good && boxes[y].x0 < boxes[x].x1; ++y) {
                    if (boxes[y].y0 >= boxes[x].y1 || boxes[x].y0 >= boxes[y].y1) continue;
                    const int u = boxes[y].t;
                    const double* B[3] = {m.verts[m.idx[u * 3]].flat, m.verts[m.idx[u * 3 + 1]].flat, m.verts[m.idx[u * 3 + 2]].flat};
                    if (triOverlap(A, B)) good = false;
                }
            }
        }
        if (!good) {
            size_t k = 0;
            for (const auto& group : members) for (uint32_t v : group) { m.verts[v].flat[0] = backup[k][0]; m.verts[v].flat[1] = backup[k][1]; ++k; }
        }
    };
    sideBySide(todo.size(), [&](size_t k) { try { relaxIsland(todo[k]); } catch (...) {} }); // an island that can't be relaxed keeps its first unwrap
}

// Whether an edge's two faces meet without a crease: their outward normals agree, within a degree, at five points
// along it. Measured rather than read from the kernel's continuity flags, which a boolean doesn't always set.
bool Builder::tangentEdge(const EdgeData& d) const {
    double t0, t1;
    BRep_Tool::Range(d.edge, t0, t1);
    for (int k = 0; k < 5; ++k) {
        const double t = t0 + (t1 - t0) * (k + 0.5) / 5;
        gp_Vec normal[2];
        for (int side = 0; side < 2; ++side) {
            const TopoDS_Face& face = build.faces[d.faces[side]].face; // as it sits in the shape, so its normal points out
            double a, b;
            Handle(Geom2d_Curve) pc = BRep_Tool::CurveOnSurface(d.edge, face, a, b);
            if (pc.IsNull()) return false;
            const gp_Pnt2d uv = pc->Value(t);
            BRepAdaptor_Surface s(face, false);
            gp_Pnt p; gp_Vec du, dv;
            s.D1(uv.X(), uv.Y(), p, du, dv);
            normal[side] = du.Crossed(dv);
            if (normal[side].Magnitude() < 1e-12) return false;
            if (face.Orientation() == TopAbs_REVERSED) normal[side].Reverse();
        }
        if (normal[0].Angle(normal[1]) > kPi / 180) return false;
    }
    return true;
}

// "Not a seam" on a ring: faces that turn round one axis, joined across the circles between them, unwrap together as one
// strip, opened at their lengthwise seam. Across, the angle times their mean radius; down, the distance along the
// profile. Exact on a cylinder; elsewhere it stretches across by radius / mean radius, measured like any other stretch.
// Every joined edge's two faces are coaxial and the edge is a circle round that axis. Returns the edges it joined.
std::set<const EdgeData*> Builder::joinRings() {
    std::set<const EdgeData*> joined;
    const int nf = (int)build.faces.size();
    auto axisOf = [&](int f, gp_Ax1& ax) { // a face whose u is its angle round an axis
        BRepAdaptor_Surface a(build.faces[f].face, true);
        switch (a.GetType()) {
        case GeomAbs_Cylinder: ax = a.Cylinder().Axis(); return true;
        case GeomAbs_Cone: ax = a.Cone().Axis(); return true;
        case GeomAbs_Torus: ax = a.Torus().Axis(); return true;
        case GeomAbs_Sphere: ax = a.Sphere().Position().Axis(); return true;
        case GeomAbs_SurfaceOfRevolution: ax = a.AxeOfRevolution(); return true;
        default: return false;
        }
    };
    auto coaxial = [](const gp_Ax1& a, gp_Ax1 b) { if (a.Direction().Dot(b.Direction()) < 0) b.Reverse(); return a.IsCoaxial(b, 1e-7, 1e-7); };
    auto keyOf = [&](const EdgeData& d) { return edgeKey(build.faces[d.faces[0]].root, build.faces[d.faces[1]].root); };
    std::vector<int> parent(nf);
    std::iota(parent.begin(), parent.end(), 0);
    auto find = [&](int a) { while (parent[a] != a) a = parent[a] = parent[parent[a]]; return a; };
    std::vector<const EdgeData*> asked;
    for (const EdgeData& d : edges) {
        if (d.faces.size() != 2 || d.faces[0] == d.faces[1] || d.isLine || d.degenerate || d.pts.empty()) continue;
        if (build.faces[d.faces[0]].root == build.faces[d.faces[1]].root) continue;
        auto it = part.edgeModes.find(keyOf(d));
        if (it == part.edgeModes.end() || it->second != EdgeMode::NoSeam) continue;
        // At least one side tells the axis (a blend is often a freeform surface); strip() checks the other turns round it.
        gp_Ax1 a, b;
        const bool ha = axisOf(d.faces[0], a), hb = axisOf(d.faces[1], b);
        if ((!ha && !hb) || (ha && hb && !coaxial(a, b))) continue;
        if (!ha) a = b;
        const gp_Lin line(a);
        auto height = [&](const gp_Pnt& p) { return gp_Vec(a.Location(), p).Dot(gp_Vec(a.Direction())); };
        bool round = true;
        for (const gp_Pnt& p : d.pts)
            if (std::abs(line.Distance(p) - line.Distance(d.pts[0])) > 1e-7 || std::abs(height(p) - height(d.pts[0])) > 1e-7) round = false;
        if (!round) continue;
        asked.push_back(&d);
        parent[find(d.faces[0])] = find(d.faces[1]);
    }
    if (asked.empty()) return joined;
    std::map<int, std::set<int>> facesOfIsland;
    for (size_t t = 0; t < m.triFace.size(); ++t) facesOfIsland[m.triIsland[t]].insert(m.triFace[t]);
    std::map<int, std::vector<const EdgeData*>> edgesOf;
    for (const EdgeData* d : asked) edgesOf[find(d->faces[0])].push_back(d);

    auto strip = [&](const std::vector<int>& fs, const std::vector<const EdgeData*>& es, std::string& why) {
        std::vector<char> in(nf, 0);
        for (int f : fs) in[f] = 1;
        for (const auto& [isl, owners] : facesOfIsland) {
            bool mine = false, other = false;
            for (int f : owners) (in[f] ? mine : other) = true;
            if (mine && other) { why = "one of these faces shares its island with a face that isn't joined"; return false; }
        }
        gp_Ax1 ax;
        bool have = false;
        for (int f : fs) {
            gp_Ax1 b;
            if (!axisOf(f, b)) continue;
            if (!have) { ax = b; have = true; }
            else if (!coaxial(ax, b)) { why = "the faces joined to it don't turn round one axis"; return false; }
        }
        if (!have) { why = "none of these faces has an axis of its own"; return false; }
        const gp_Pnt O = ax.Location();
        const gp_Vec Z(ax.Direction());
        auto rz = [&](const gp_Pnt& p) { const gp_Vec d(O, p); const double z = d.Dot(Z); return std::array<double, 2>{(d - Z * z).Magnitude(), z}; };
        // Each face's profile, from one rim to the other, as (r, z) points: its parameter line that moves in (r, z), while
        // the other stays put, as it goes round the axis. A freeform blend's way round is only near a circle: it may
        // stray by a ten-thousandth of the profile's length.
        struct Piece { std::vector<std::array<double, 2>> pts; std::vector<double> len; bool rev = false; double offset = 0; };
        std::map<int, Piece> ps;
        for (int f : fs) {
            BRepAdaptor_Surface a(build.faces[f].face, true);
            double u0, u1, v0, v1;
            BRepTools::UVBounds(build.faces[f].face, u0, u1, v0, v1);
            auto isoline = [&](bool alongU) {
                std::vector<std::array<double, 2>> out;
                for (int k = 0; k <= 256; ++k)
                    out.push_back(rz(alongU ? a.Value(u0 + (u1 - u0) * k / 256, 0.5 * (v0 + v1)) : a.Value(0.5 * (u0 + u1), v0 + (v1 - v0) * k / 256)));
                return out;
            };
            auto spread = [](const std::vector<std::array<double, 2>>& pts) { double s = 0; for (const auto& p : pts) s = std::max(s, std::hypot(p[0] - pts[0][0], p[1] - pts[0][1])); return s; };
            std::vector<std::array<double, 2>> alongU = isoline(true), alongV = isoline(false);
            const bool uRound = spread(alongU) < spread(alongV);
            Piece& P = ps[f];
            P.pts = uRound ? alongV : alongU;
            P.len.push_back(0);
            for (size_t k = 1; k < P.pts.size(); ++k) P.len.push_back(P.len.back() + std::hypot(P.pts[k][0] - P.pts[k - 1][0], P.pts[k][1] - P.pts[k - 1][1]));
            if (spread(uRound ? alongU : alongV) > 1e-4 * P.len.back() + 1e-7) { why = build.faces[f].id + " doesn't turn round the axis"; return false; }
        }
        // The faces in a row along the profile, through the joined circles: a path, never a branch or a loop.
        std::map<int, std::vector<std::pair<int, const EdgeData*>>> next;
        for (const EdgeData* d : es) {
            next[d->faces[0]].push_back({d->faces[1], d});
            next[d->faces[1]].push_back({d->faces[0], d});
        }
        int start = -1;
        for (auto& [f, ns] : next) {
            std::set<int> distinct;
            for (const auto& n : ns) distinct.insert(n.first);
            if (distinct.size() > 2) { why = "three of these faces meet at one rim"; return false; }
            if (distinct.size() == 1 && start < 0) start = f;
        }
        if (start < 0) { why = "these faces' profile closes on itself"; return false; }
        auto dist2 = [](const std::array<double, 2>& a, const std::array<double, 2>& b) { return (a[0] - b[0]) * (a[0] - b[0]) + (a[1] - b[1]) * (a[1] - b[1]); };
        std::vector<std::pair<std::array<double, 2>, double>> junctions; // each joined circle's (r, z) and distance along
        std::set<int> done;
        int cur = start, prev = -1;
        const EdgeData* entry = nullptr;
        double s = 0;
        for (;;) {
            done.insert(cur);
            Piece& P = ps[cur];
            int nxt = -1;
            const EdgeData* exit = nullptr;
            for (const auto& [n, d] : next[cur]) if (n != prev && !done.count(n)) { nxt = n; exit = d; }
            // The piece runs from the circle it came in by, or toward the one it leaves by.
            if (entry) P.rev = dist2(P.pts.back(), rz(entry->pts.front())) < dist2(P.pts.front(), rz(entry->pts.front()));
            else if (exit) P.rev = dist2(P.pts.front(), rz(exit->pts.front())) < dist2(P.pts.back(), rz(exit->pts.front()));
            P.offset = s;
            s += P.len.back();
            if (nxt < 0) break;
            junctions.push_back({rz(exit->pts.front()), s});
            prev = cur; cur = nxt; entry = exit;
        }
        if (done.size() != fs.size()) { why = "these faces' profile closes on itself"; return false; }

        // The strip opens at the faces' lengthwise seam, else at the widest gap round the axis.
        gp_Vec X;
        for (const EdgeData& d : edges) {
            if (d.faces.size() != 1 || d.degenerate || d.pts.empty() || !in[d.faces[0]] || !BRep_Tool::IsClosed(d.edge, build.faces[d.faces[0]].face)) continue;
            const gp_Vec v(O, d.pts[d.pts.size() / 2]);
            const gp_Vec r = v - Z * v.Dot(Z);
            if (r.Magnitude() > 1e-9) { X = r.Normalized(); break; }
        }
        std::vector<int> tris;
        for (size_t t = 0; t < m.triFace.size(); ++t) if (in[m.triFace[t]]) tris.push_back((int)t);
        if (tris.empty()) { why = "these faces have no triangles"; return false; }
        if (X.Magnitude() < 0.5) {
            gp_Vec any = std::abs(Z.X()) < 0.9 ? gp_Vec(1, 0, 0) : gp_Vec(0, 1, 0);
            any = (any - Z * any.Dot(Z)).Normalized();
            const gp_Vec Y0 = Z.Crossed(any);
            std::vector<double> as;
            for (int t : tris) for (int k = 0; k < 3; ++k) {
                const double* p = m.verts[m.idx[t * 3 + k]].p;
                const gp_Vec v(O, gp_Pnt(p[0], p[1], p[2]));
                const gp_Vec r = v - Z * v.Dot(Z);
                if (r.Magnitude() > 1e-9) as.push_back(std::atan2(r.Dot(Y0), r.Dot(any)));
            }
            std::sort(as.begin(), as.end());
            double gap = -1, at = 0;
            for (size_t i = 0; i < as.size(); ++i) {
                const double a = as[i], b = i + 1 < as.size() ? as[i + 1] : as[0] + 2 * kPi;
                if (b - a > gap) { gap = b - a; at = 0.5 * (a + b); }
            }
            X = any * std::cos(at) + Y0 * std::sin(at);
        }
        const gp_Vec Y = Z.Crossed(X);
        auto angle = [&](const gp_XYZ& p) { // from the opening, in [0, 2 pi)
            const gp_Vec v(O, gp_Pnt(p));
            const double a = std::atan2(v.Dot(Y), v.Dot(X));
            return a < 0 ? a + 2 * kPi : a;
        };
        // Each vertex takes its angle on the side of the opening its triangles are; one used on both sides is split.
        std::map<uint32_t, std::vector<std::pair<double, uint32_t>>> copies;
        std::map<uint32_t, double> angleOf;
        std::map<uint32_t, int> faceOf;
        double area = 0, radius = 0;
        for (int t : tris) {
            gp_XYZ c(0, 0, 0);
            for (int k = 0; k < 3; ++k) { const double* p = m.verts[m.idx[t * 3 + k]].p; c += gp_XYZ(p[0], p[1], p[2]); }
            c /= 3;
            const double tc = angle(c);
            const double* p0 = m.verts[m.idx[t * 3]].p; const double* p1 = m.verts[m.idx[t * 3 + 1]].p; const double* p2 = m.verts[m.idx[t * 3 + 2]].p;
            const double a = 0.5 * gp_Vec(gp_Pnt(p0[0], p0[1], p0[2]), gp_Pnt(p1[0], p1[1], p1[2])).Crossed(gp_Vec(gp_Pnt(p0[0], p0[1], p0[2]), gp_Pnt(p2[0], p2[1], p2[2]))).Magnitude();
            area += a;
            radius += a * rz(gp_Pnt(c))[0];
            for (int k = 0; k < 3; ++k) {
                const uint32_t vi = m.idx[t * 3 + k];
                const double* p = m.verts[vi].p;
                const gp_XYZ q(p[0], p[1], p[2]);
                double th = rz(gp_Pnt(q))[0] < 1e-12 ? tc : angle(q); // a point on the axis has no angle of its own
                th += 2 * kPi * std::round((tc - th) / (2 * kPi));
                auto& cs = copies[vi];
                uint32_t use = vi;
                bool found = false;
                for (const auto& [val, idx] : cs) if (std::abs(val - th) < 1e-9) { use = idx; found = true; }
                if (!found) {
                    if (!cs.empty()) { use = (uint32_t)m.verts.size(); const Vert copy = m.verts[vi]; m.verts.push_back(copy); }
                    cs.push_back({th, use});
                }
                m.idx[t * 3 + k] = use;
                angleOf[use] = th;
                faceOf[use] = m.triFace[t];
            }
        }
        if (area <= 0 || radius / area < 1e-9) { why = "these faces lie on their axis"; return false; }
        const double R = radius / area;
        double rLo = 1e300, rHi = 0;
        for (const auto& [vi, th] : angleOf) { const double r = rz(gp_Pnt(m.verts[vi].p[0], m.verts[vi].p[1], m.verts[vi].p[2]))[0]; rLo = std::min(rLo, r); rHi = std::max(rHi, r); }
        const double stretch = std::max(rHi / R - 1, 1 - rLo / R);
        if (stretch > 0.05) {
            char buf[160];
            std::snprintf(buf, sizeof buf, ": joined as one strip, which stretches across by up to %d%% (radius %.4g to %.4g, laid out at %.4g).", (int)std::lround(stretch * 100), rLo, rHi, R);
            m.issues.push_back({Issue::Warn, keyOf(*es[0]) + buf});
        }
        for (auto& [vi, th] : angleOf) {
            Vert& v = m.verts[vi];
            const std::array<double, 2> q = rz(gp_Pnt(v.p[0], v.p[1], v.p[2]));
            double along = -1;
            for (const auto& [at, js] : junctions) if (dist2(q, at) < 1e-18) along = js; // a joined circle: the same on both sides
            if (along < 0) {
                const Piece& P = ps[faceOf[vi]];
                double best = 1e300, local = 0;
                for (size_t k = 0; k + 1 < P.pts.size(); ++k) {
                    const double dx = P.pts[k + 1][0] - P.pts[k][0], dy = P.pts[k + 1][1] - P.pts[k][1], l2 = dx * dx + dy * dy;
                    const double f = l2 > 0 ? std::clamp(((q[0] - P.pts[k][0]) * dx + (q[1] - P.pts[k][1]) * dy) / l2, 0.0, 1.0) : 0;
                    const double ex = P.pts[k][0] + f * dx - q[0], ey = P.pts[k][1] + f * dy - q[1], d = ex * ex + ey * ey;
                    if (d < best) { best = d; local = P.len[k] + f * (P.len[k + 1] - P.len[k]); }
                }
                along = P.offset + (P.rev ? P.len.back() - local : local);
            }
            v.flat[0] = R * th;
            v.flat[1] = along;
        }
        double signedArea = 0;
        for (int t : tris) signedArea += triArea2(m.verts[m.idx[t * 3]].flat, m.verts[m.idx[t * 3 + 1]].flat, m.verts[m.idx[t * 3 + 2]].flat);
        if (signedArea < 0) for (auto& [vi, th] : angleOf) m.verts[vi].flat[0] = -m.verts[vi].flat[0];
        const int target = m.triIsland[tris[0]];
        for (int t : tris) {
            if (m.triIsland[t] != target) m.islands[m.triIsland[t]].face = -1; // merged
            m.triIsland[t] = target;
        }
        return true;
    };
    for (const auto& [root, es] : edgesOf) {
        std::vector<int> fs;
        for (int f = 0; f < nf; ++f) if (find(f) == root) fs.push_back(f);
        std::string why;
        if (strip(fs, es, why)) for (const EdgeData* d : es) joined.insert(d);
        else for (const EdgeData* d : es) m.issues.push_back({Issue::Warn, keyOf(*d) + ": " + why + ", so it stays a seam."});
    }
    return joined;
}

// Unfolds across a straight edge marked "not a seam", the one case that stays free of stretching; rings: joinRings.
void Builder::applyHinges() {
    const std::set<const EdgeData*> ringJoined = joinRings();
    std::set<std::string> matched;
    // A surface body's free edge: one face, not that face's seam, and not a cone's tip.
    auto isOpen = [&](const EdgeData& d) { return d.faces.size() == 1 && !d.degenerate && !BRep_Tool::Degenerated(d.edge) && !BRep_Tool::IsClosed(d.edge, build.faces[d.faces[0]].face); };
    for (const EdgeData& d : edges) {
        if (d.faces.size() == 1) {
            const std::string& r = build.faces[d.faces[0]].root;
            matched.insert(isOpen(d) ? edgeKey(r, kOpenEdgeSide) : edgeKey(r, r));
        } else if (d.faces.size() == 2) matched.insert(edgeKey(build.faces[d.faces[0]].root, build.faces[d.faces[1]].root));
    }
    for (const auto& [key, mode] : part.edgeModes)
        if (!matched.count(key) && mode != EdgeMode::Auto)
            m.issues.push_back({Issue::Warn, "Seam setting on " + key + " has no matching edge now. It is kept and inactive."});

    for (const EdgeData& d : edges) {
        EdgeInfo info;
        const std::string& ra = build.faces[d.faces[0]].root;
        const std::string& rb = build.faces[d.faces.size() > 1 ? d.faces[1] : d.faces[0]].root;
        info.open = isOpen(d);
        info.key = info.open ? edgeKey(ra, kOpenEdgeSide) : edgeKey(ra, rb);
        info.wallSeam = !info.open && ra == rb; // the seam of a wrapping face, or the join where a cut made the kernel split one in two
        info.smooth = d.faces.size() == 2 && !d.degenerate && !info.wallSeam && tangentEdge(d);
        for (const auto& p : d.pts) info.poly.push_back({p.X(), p.Y(), p.Z()});
        auto it = part.edgeModes.find(info.key);
        EdgeMode mode = it == part.edgeModes.end() ? EdgeMode::Auto : it->second;
        if (mode == EdgeMode::NoSeam && ringJoined.count(&d)) {
            info.seam = false;
        } else if (mode == EdgeMode::NoSeam) {
            if (d.faces.size() < 2) {
                m.issues.push_back({Issue::Warn, info.key + ": this seam opens a wrapping surface, so it has to stay."});
            } else if (!d.isLine) {
                // joinRings warned already when it was a ring it couldn't lay out
                bool warned = false;
                for (const Issue& is : m.issues) if (is.msg.rfind(info.key + ":", 0) == 0) warned = true;
                if (!warned) m.issues.push_back({Issue::Warn, info.key + ": a curved edge joins two islands only between faces turning round the same axis, so it stays a seam."});
            } else {
                auto locate = [&](int face, const gp_Pnt& p, int& vert, int& isl) {
                    for (size_t t = 0; t < m.triFace.size(); ++t) {
                        if (m.triFace[t] != face) continue;
                        for (int k = 0; k < 3; ++k) {
                            const Vert& v = m.verts[m.idx[t * 3 + k]];
                            if (p.SquareDistance(gp_Pnt(v.p[0], v.p[1], v.p[2])) < 1e-12) { vert = m.idx[t * 3 + k]; isl = m.triIsland[t]; return true; }
                        }
                    }
                    return false;
                };
                int a0, a1, b0, b1, ia, ia2, ib, ib2;
                bool found = locate(d.faces[0], d.pts.front(), a0, ia) && locate(d.faces[0], d.pts.back(), a1, ia2) &&
                             locate(d.faces[1], d.pts.front(), b0, ib) && locate(d.faces[1], d.pts.back(), b1, ib2);
                if (found && ia == ia2 && ib == ib2 && ia != ib) {
                    std::vector<Vert> backup = m.verts;
                    double angA = std::atan2(m.verts[a1].flat[1] - m.verts[a0].flat[1], m.verts[a1].flat[0] - m.verts[a0].flat[0]);
                    double angB = std::atan2(m.verts[b1].flat[1] - m.verts[b0].flat[1], m.verts[b1].flat[0] - m.verts[b0].flat[0]);
                    double rot = angA - angB, c = std::cos(rot), s = std::sin(rot);
                    double bx = m.verts[b0].flat[0], by = m.verts[b0].flat[1];
                    transformIsland(m, ib, c, s, m.verts[a0].flat[0] - (c * bx - s * by), m.verts[a0].flat[1] - (s * bx + c * by), false);
                    bool overlap = false;
                    for (size_t t = 0; t < m.triIsland.size() && !overlap; ++t) {
                        if (m.triIsland[t] != ib) continue;
                        const double* A[3] = {m.verts[m.idx[t * 3]].flat, m.verts[m.idx[t * 3 + 1]].flat, m.verts[m.idx[t * 3 + 2]].flat};
                        for (size_t u = 0; u < m.triIsland.size() && !overlap; ++u) {
                            if (m.triIsland[u] != ia) continue;
                            const double* B[3] = {m.verts[m.idx[u * 3]].flat, m.verts[m.idx[u * 3 + 1]].flat, m.verts[m.idx[u * 3 + 2]].flat};
                            overlap = triOverlap(A, B);
                        }
                    }
                    if (overlap) {
                        m.verts = backup;
                        m.issues.push_back({Issue::Warn, info.key + ": joining these islands would make them overlap, so it stays a seam."});
                    } else {
                        for (auto& t : m.triIsland) if (t == ib) t = ia;
                        m.islands[ib].face = -1; // merged
                        info.seam = false;
                    }
                }
            }
        }
        m.edges.push_back(info);
    }
    // Remove merged islands and renumber.
    std::vector<int> remap(m.islands.size(), -1);
    std::vector<Island> keep;
    for (size_t i = 0; i < m.islands.size(); ++i)
        if (m.islands[i].face >= 0) { remap[i] = (int)keep.size(); keep.push_back(m.islands[i]); }
    for (auto& t : m.triIsland) t = remap[t];
    m.islands = keep;
}

// Shelf packing at a fixed real-world density: the atlas grows, islands never rescale.
void Builder::pack() {
    const int n = (int)m.islands.size();
    std::vector<double> minX(n, 1e300), minY(n, 1e300), maxX(n, -1e300), maxY(n, -1e300);
    for (size_t t = 0; t < m.triIsland.size(); ++t) {
        int i = m.triIsland[t];
        for (int k = 0; k < 3; ++k) {
            const Vert& v = m.verts[m.idx[t * 3 + k]];
            minX[i] = std::min(minX[i], v.flat[0]); maxX[i] = std::max(maxX[i], v.flat[0]);
            minY[i] = std::min(minY[i], v.flat[1]); maxY[i] = std::max(maxY[i], v.flat[1]);
        }
    }
    const double ppm = part.pxPerMeter;
    const int pad = part.paddingPx;
    std::vector<int> order(n);
    std::iota(order.begin(), order.end(), 0);
    for (int i = 0; i < n; ++i) {
        m.islands[i].w = maxX[i] - minX[i];
        m.islands[i].h = maxY[i] - minY[i];
        m.islands[i].pw = std::max(1, (int)std::ceil(m.islands[i].w * ppm));
        m.islands[i].ph = std::max(1, (int)std::ceil(m.islands[i].h * ppm));
    }
    std::sort(order.begin(), order.end(), [&](int a, int b) {
        if (m.islands[a].ph != m.islands[b].ph) return m.islands[a].ph > m.islands[b].ph;
        return m.islands[a].id < m.islands[b].id;
    });
    int S = 0;
    for (int size = 64; size <= 65536 && !S; size *= 2) {
        int x = pad, y = pad, shelf = 0;
        bool fits = true;
        for (int i : order) {
            const Island& is = m.islands[i];
            if (is.pw + 2 * pad > size) { fits = false; break; }
            if (x + is.pw + pad > size) { x = pad; y += shelf + pad; shelf = 0; }
            if (y + is.ph + pad > size) { fits = false; break; }
            x += is.pw + pad;
            shelf = std::max(shelf, is.ph);
        }
        if (fits) S = size;
    }
    if (!S) { m.issues.push_back({Issue::Error, "UV islands do not fit a 65536 px atlas at this density."}); return; }
    int x = pad, y = pad, shelf = 0;
    for (int i : order) {
        Island& is = m.islands[i];
        if (x + is.pw + pad > S) { x = pad; y += shelf + pad; shelf = 0; }
        is.px = x; is.py = y;
        x += is.pw + pad;
        shelf = std::max(shelf, is.ph);
    }
    m.atlas = S;
    std::vector<char> done(m.verts.size(), 0);
    for (size_t t = 0; t < m.triIsland.size(); ++t) {
        const Island& is = m.islands[m.triIsland[t]];
        int isl = m.triIsland[t];
        for (int k = 0; k < 3; ++k) {
            uint32_t vi = m.idx[t * 3 + k];
            if (done[vi]) continue;
            done[vi] = 1;
            Vert& v = m.verts[vi];
            v.uv[0] = (is.px + (v.flat[0] - minX[isl]) * ppm) / S;
            v.uv[1] = (is.py + (v.flat[1] - minY[isl]) * ppm) / S;
        }
    }
}

void Builder::run() {
    auto lapAt = std::chrono::steady_clock::now();
    auto lap = [&](const char* name) {
        const auto now = std::chrono::steady_clock::now();
        m.phaseMs.push_back({name, std::chrono::duration<double, std::milli>(now - lapAt).count()});
        lapAt = now;
    };
    mapShape();
    joinTinyEdges();
    setupGrids();
    lap("grids");
    resolveCoaxial();
    findMirrors();
    computeLines();
    lap("lines");
    alignBlends();
    applySegments();
    setupRings();
    if (simple) holeRows(); else setupHoleBoxes();
    lap("blends");
    const std::vector<Issue> baseIssues = m.issues;
    // Lines carried across flat faces onto their straight edges; each round can open the way for the next.
    // Once nothing more spreads, odd faces are paired up (evenFlatFaces), which can open the way for more.
    spread.clear();
    evenCount.clear();
    lineDir.clear();
    levelOf.clear();
    for (int round = 0; round < 24 && simple; ++round) {
        discretizeEdges();
        const bool carried = featureLines(), looped = levelRows();
        if (!carried && !looped) break;
    }
    for (int round = 0; round < 24 && !simple; ++round) {
        discretizeEdges();
        if (spreadLines()) continue;
        if (fitBoxRows()) continue;
        if (!evenFlatFaces()) break;
    }
    lap("spread");
    bool ok = true;
    for (int pass = 0; pass < 6; ++pass) {
        m.verts.clear(); m.idx.clear(); m.triFace.clear(); m.triIsland.clear(); m.triCell.clear(); m.polys.clear(); m.islands.clear(); m.cutSegs.clear();
        m.issues = baseIssues;
        refineRequested = false;
        ok = true;
        discretizeEdges();
        // Faces mesh side by side on every core, each into its own piece, then the pieces join in face order, so the
        // mesh is the same as one face after another. A kernel error or a crash in one is reported as before.
        const int nf = (int)build.faces.size();
        struct Piece { GameMesh out; std::vector<std::pair<int, double>> wants; bool ok = false, crashed = false; std::string kernelError; };
        std::vector<Piece> pieces(nf);
        sideBySide(nf, [&](size_t i) {
            struct Job { Builder* b; int i; Piece* p; } job{this, (int)i, &pieces[i]};
            pieces[i].crashed = !guardedCall([](void* arg) {
                Job* j = (Job*)arg;
                try {
                    const int r = j->b->ringOf[j->i];
                    if (r < 0) j->p->ok = j->b->meshFace(j->i, j->p->out, j->p->wants);
                    else if (j->b->rings[r].pieces.front() == j->i) j->p->ok = j->b->meshRing(j->b->rings[r], j->p->out); // the ring, once
                    else j->p->ok = true;
                }
                catch (const Standard_Failure& e) { j->p->kernelError = e.GetMessageString(); }
            }, &job);
        });        for (int i = 0; i < nf; ++i) {
            Piece& p = pieces[i];
            if (p.crashed) throw std::runtime_error("crash");
            if (!p.kernelError.empty()) throw Standard_Failure(p.kernelError.c_str());
            for (const auto& [edge, at] : p.wants) if (refine[edge].insert(at).second) refineRequested = true;
            const uint32_t base = (uint32_t)m.verts.size();
            const int islandBase = (int)m.islands.size();
            m.verts.insert(m.verts.end(), p.out.verts.begin(), p.out.verts.end());
            for (uint32_t v : p.out.idx) m.idx.push_back(base + v);
            m.triFace.insert(m.triFace.end(), p.out.triFace.begin(), p.out.triFace.end());
            for (int isl : p.out.triIsland) m.triIsland.push_back(islandBase + isl);
            m.triCell.insert(m.triCell.end(), p.out.triCell.begin(), p.out.triCell.end());
            m.islands.insert(m.islands.end(), p.out.islands.begin(), p.out.islands.end());
            m.cutSegs.insert(m.cutSegs.end(), p.out.cutSegs.begin(), p.out.cutSegs.end());
            m.issues.insert(m.issues.end(), p.out.issues.begin(), p.out.issues.end());
            if (!p.ok) {
                ok = false;
                bool reported = false;
                for (const auto& is : m.issues) if (is.sev == Issue::Error && is.msg.rfind(build.faces[i].id, 0) == 0) reported = true;
                if (!reported) m.issues.push_back({Issue::Error, build.faces[i].id + ": face could not be meshed."});
            }
        }
        if (!refineRequested) break;
    }
    lap("faces");
    if (!ok) return;
    removePockets();
    orientIslands();
    lap("islands");
    relaxCurved();
    lap("relax");
    applyHinges();
    buildQuads();
    lap("quads");
    pack();
    lap("pack");
    if (!m.atlas) return;

    faceStats();
    lap("stats");
    m.ok = true;
}

// What each face is and how well it unwrapped, and a note for those that had to stretch.
void Builder::faceStats() {
    m.faces.resize(build.faces.size());
    TopTools_IndexedMapOfShape known;
    for (const FaceRec& r : build.faces) known.Add(r.face);
    std::vector<int> sheetOf(known.Extent() + 1, 0);
    int sheets = 0;
    if (!build.shape.IsNull()) {
        for (TopExp_Explorer shell(build.shape, TopAbs_SHELL, TopAbs_SOLID); shell.More(); shell.Next()) {
            ++sheets;
            for (TopExp_Explorer face(shell.Current(), TopAbs_FACE); face.More(); face.Next()) sheetOf[known.FindIndex(face.Current())] = sheets;
        }
        for (TopExp_Explorer face(build.shape, TopAbs_FACE, TopAbs_SHELL); face.More(); face.Next()) sheetOf[known.FindIndex(face.Current())] = ++sheets;
    }
    for (size_t i = 0; i < build.faces.size(); ++i) {
        m.faces[i].sheet = sheetOf[known.FindIndex(build.faces[i].face)];
        FaceStat& s = m.faces[i];
        s.id = build.faces[i].id; s.root = build.faces[i].root; s.feature = build.faces[i].feature;
        s.material = faceMaterial(part, s.root, s.feature);
        BRepAdaptor_Surface a(build.faces[i].face, true);
        s.surface = a.GetType() == GeomAbs_Plane ? "plane" : a.GetType() == GeomAbs_Cylinder ? "cylinder" : a.GetType() == GeomAbs_Cone ? "cone"
                  : a.GetType() == GeomAbs_Torus ? "torus" : a.GetType() == GeomAbs_Sphere ? "sphere" : "freeform";
        s.sides = grids[i].sides;
        s.developable = grids[i].developable;
    }
    double px2 = part.pxPerMeter * part.pxPerMeter;
    for (size_t t = 0; t < m.triFace.size(); ++t) {
        FaceStat& s = m.faces[m.triFace[t]];
        ++s.tris;
        const Vert& a = m.verts[m.idx[t * 3]]; const Vert& b = m.verts[m.idx[t * 3 + 1]]; const Vert& c = m.verts[m.idx[t * 3 + 2]];
        gp_Vec e1(a.p[0], a.p[1], a.p[2]), e2(b.p[0] - a.p[0], b.p[1] - a.p[1], b.p[2] - a.p[2]), e3(c.p[0] - a.p[0], c.p[1] - a.p[1], c.p[2] - a.p[2]);
        (void)e1; (void)px2;
        s.stretch = std::max(s.stretch, triLengthError(a, b, c, m.atlas, part.pxPerMeter));
    }
    for (const FaceStat& s : m.faces)
        if (!s.developable && s.stretch > 0.05)
            m.issues.push_back({Issue::Info, s.id + " is doubly curved; its UV density varies by up to " + std::to_string((int)std::lround(s.stretch * 100)) + "%."});
}

// --- UVs for a mesh made elsewhere (the feature layout, flayout.cpp) ---

// Whether two faces lie on one surface that unrolls exactly (a wall the kernel stored in pieces).
static bool sameSurface(const TopoDS_Face& fa, const TopoDS_Face& fb) {
    BRepAdaptor_Surface a(fa, true), b(fb, true);
    if (a.GetType() != b.GetType()) return false;
    const double len = 1e-7, ang = 1e-7;
    switch (a.GetType()) {
    case GeomAbs_Plane: return a.Plane().Axis().IsParallel(b.Plane().Axis(), ang) && a.Plane().Distance(b.Plane().Location()) < len;
    case GeomAbs_Cylinder: return std::abs(a.Cylinder().Radius() - b.Cylinder().Radius()) < len && a.Cylinder().Axis().IsCoaxial(b.Cylinder().Axis(), ang, len);
    case GeomAbs_Cone: return a.Cone().Apex().Distance(b.Cone().Apex()) < len && a.Cone().Axis().IsParallel(b.Cone().Axis(), ang) && std::abs(std::abs(a.Cone().SemiAngle()) - std::abs(b.Cone().SemiAngle())) < ang;
    case GeomAbs_Sphere: return std::abs(a.Sphere().Radius() - b.Sphere().Radius()) < len && a.Sphere().Location().Distance(b.Sphere().Location()) < len;
    default: return false;
    }
}

// Flattens a disc of triangles with the least change of angles (least squares conformal map), then scales it to its
// real area. Exact for anything that unrolls. pts in 3D, tris wound as seen from outside.
static void flattenConformal(const std::vector<gp_Pnt>& pts, const std::vector<std::array<int, 3>>& tris, std::vector<std::array<double, 2>>& out) {
    const int n = (int)pts.size();
    out.assign(n, {0, 0});
    auto farthest = [&](int from) { int best = from; double d = -1; for (int i = 0; i < n; ++i) if (const double e = pts[from].SquareDistance(pts[i]); e > d) { d = e; best = i; } return best; };
    const int pa = farthest(0), pb = farthest(pa);
    if (pa == pb) return;
    struct Row { int v[3]; double wr[3], wi[3]; };
    std::vector<Row> rows;
    double area3 = 0;
    for (const auto& t : tris) {
        const gp_Vec e1(pts[t[0]], pts[t[1]]), e2(pts[t[0]], pts[t[2]]);
        const double l = e1.Magnitude(), twice = e1.Crossed(e2).Magnitude();
        if (l < 1e-12 || twice < 1e-16) continue;
        const double x2 = l, x3 = e2.Dot(e1) / l, y3 = twice / l, s = 1 / std::sqrt(twice);
        rows.push_back({{t[0], t[1], t[2]}, {(x3 - x2) * s, -x3 * s, x2 * s}, {y3 * s, -y3 * s, 0}});
        area3 += twice / 2;
    }
    // Unknowns x[2i], x[2i + 1]: a point's place. Conjugate gradient on the normal equations, two points pinned.
    std::vector<double> x(2 * n, 0.0), r(2 * n), z(2 * n), p, Ap, diag(2 * n, 0.0);
    x[2 * pb] = pts[pa].Distance(pts[pb]);
    auto fixed = [&](int i) { return i / 2 == pa || i / 2 == pb; };
    auto apply = [&](const std::vector<double>& v, std::vector<double>& o) {
        o.assign(2 * n, 0.0);
        for (const Row& w : rows) {
            double re = 0, im = 0;
            for (int k = 0; k < 3; ++k) { const double a = v[2 * w.v[k]], b = v[2 * w.v[k] + 1]; re += w.wr[k] * a - w.wi[k] * b; im += w.wi[k] * a + w.wr[k] * b; }
            for (int k = 0; k < 3; ++k) { o[2 * w.v[k]] += w.wr[k] * re + w.wi[k] * im; o[2 * w.v[k] + 1] += -w.wi[k] * re + w.wr[k] * im; }
        }
        for (int i : {2 * pa, 2 * pa + 1, 2 * pb, 2 * pb + 1}) o[i] = 0;
    };
    for (const Row& w : rows) for (int k = 0; k < 3; ++k) { const double d = w.wr[k] * w.wr[k] + w.wi[k] * w.wi[k]; diag[2 * w.v[k]] += d; diag[2 * w.v[k] + 1] += d; }
    apply(x, Ap);
    double rz = 0;
    for (int i = 0; i < 2 * n; ++i) { r[i] = fixed(i) ? 0 : -Ap[i]; z[i] = diag[i] > 0 ? r[i] / diag[i] : 0; rz += r[i] * z[i]; }
    p = z;
    const double stop = rz * 1e-22;
    for (int it = 0; it < 6000 && rz > stop && rz > 0; ++it) {
        apply(p, Ap);
        double d = 0;
        for (int i = 0; i < 2 * n; ++i) d += p[i] * Ap[i];
        if (d <= 0) break;
        const double alpha = rz / d;
        double next = 0;
        for (int i = 0; i < 2 * n; ++i) { x[i] += alpha * p[i]; r[i] -= alpha * Ap[i]; z[i] = diag[i] > 0 && !fixed(i) ? r[i] / diag[i] : 0; next += r[i] * z[i]; }
        const double beta = next / rz;
        for (int i = 0; i < 2 * n; ++i) p[i] = z[i] + beta * p[i];
        rz = next;
    }
    double area2 = 0;
    for (const auto& t : tris) area2 += triArea2(&x[2 * t[0]], &x[2 * t[1]], &x[2 * t[2]]) / 2;
    const double scale = area2 > 1e-20 ? std::sqrt(area3 / area2) : 1;
    for (int i = 0; i < n; ++i) out[i] = {x[2 * i] * scale, x[2 * i + 1] * scale};
}

// Whether a flattened piece can be used: no triangle turned over, none over another, and no part more than 4 times
// the size of another next to its real size.
static bool flatOk(const std::vector<gp_Pnt>& pts, const std::vector<std::array<int, 3>>& tris, const std::vector<std::array<double, 2>>& flat) {
    double lo = 1e300, hi = 0;
    struct Box { double x0, x1, y0, y1; int t; };
    std::vector<Box> boxes;
    for (int t = 0; t < (int)tris.size(); ++t) {
        const auto& T = tris[t];
        const double a3 = gp_Vec(pts[T[0]], pts[T[1]]).Crossed(gp_Vec(pts[T[0]], pts[T[2]])).Magnitude();
        const double a2 = triArea2(flat[T[0]].data(), flat[T[1]].data(), flat[T[2]].data());
        if (!std::isfinite(a2)) return false;
        if (a3 > 1e-12) {
            if (a2 <= 0) return false;
            lo = std::min(lo, std::sqrt(a2 / a3)); hi = std::max(hi, std::sqrt(a2 / a3));
        }
        Box b{1e300, -1e300, 1e300, -1e300, t};
        for (int v : T) { b.x0 = std::min(b.x0, flat[v][0]); b.x1 = std::max(b.x1, flat[v][0]); b.y0 = std::min(b.y0, flat[v][1]); b.y1 = std::max(b.y1, flat[v][1]); }
        boxes.push_back(b);
    }
    if (hi > 4 * lo) return false;
    std::sort(boxes.begin(), boxes.end(), [](const Box& a, const Box& b) { return a.x0 < b.x0; });
    for (size_t i = 0; i < boxes.size(); ++i)
        for (size_t j = i + 1; j < boxes.size() && boxes[j].x0 < boxes[i].x1; ++j) {
            if (boxes[j].y0 >= boxes[i].y1 || boxes[i].y0 >= boxes[j].y1) continue;
            const auto& T = tris[boxes[i].t]; const auto& U = tris[boxes[j].t];
            const double* A[3] = {flat[T[0]].data(), flat[T[1]].data(), flat[T[2]].data()};
            const double* B[3] = {flat[U[0]].data(), flat[U[1]].data(), flat[U[2]].data()};
            if (triOverlap(A, B)) return false;
        }
    return true;
}

// Gives a finished quad mesh its UVs: m.polys and m.verts are set, each polygon's face is its kernel face. Seams run
// along mesh edges only: between faces, and where a face has to open. A plane, cylinder or cone unrolls exactly, each
// quad placed by its own angle, so the quads either side of the seam angle land at either end. A ball is two discs.
// Anything else is cut to a disc and flattened; a piece that would fold or overlap is cut in two until none does.
bool Builder::unwrapLayout() {
    mapShape();
    setupGrids();
    using Key = std::array<long long, 3>;
    auto keyAt = [](double x, double y, double z) { return Key{std::llround(x * 1e6), std::llround(y * 1e6), std::llround(z * 1e6)}; };
    std::map<Key, int> ids;
    std::vector<gp_Pnt> at;
    std::vector<int> pt(m.verts.size());
    for (size_t i = 0; i < m.verts.size(); ++i) {
        const Vert& v = m.verts[i];
        auto [it, fresh] = ids.insert({keyAt(v.p[0], v.p[1], v.p[2]), (int)at.size()});
        if (fresh) at.push_back(gp_Pnt(v.p[0], v.p[1], v.p[2]));
        pt[i] = it->second;
    }
    const int nq = (int)m.polys.size(), nf = (int)build.faces.size();
    for (const Poly& p : m.polys) if (p.n != 4 || p.face < 0 || p.face >= nf) return false;
    auto corner = [&](int q, int k) { return pt[m.polys[q].v[k & 3]]; };
    // Every quad winds as its kernel face does: the layout judges a side by a probe at the middle of a patch, which can
    // lie off the part (a ring round a hole).
    for (int f = 0; f < nf; ++f) {
        BRepAdaptor_Surface s(build.faces[f].face, true);
        const auto type = s.GetType();
        if (type != GeomAbs_Plane && type != GeomAbs_Cylinder && type != GeomAbs_Cone && type != GeomAbs_Sphere) continue;
        auto outward = [&](const gp_Pnt& p, gp_Pnt& on) {
            double u, v;
            if (type == GeomAbs_Plane) ElSLib::Parameters(s.Plane(), p, u, v);
            else if (type == GeomAbs_Cylinder) ElSLib::Parameters(s.Cylinder(), p, u, v);
            else if (type == GeomAbs_Cone) ElSLib::Parameters(s.Cone(), p, u, v);
            else ElSLib::Parameters(s.Sphere(), p, u, v);
            gp_Vec du, dv;
            s.D1(u, v, on, du, dv);
            gp_Vec n = du.Crossed(dv);
            if (build.faces[f].face.Orientation() == TopAbs_REVERSED) n.Reverse();
            return n;
        };
        for (int q = 0; q < nq; ++q) {
            Poly& p = m.polys[q];
            if (p.face != f) continue;
            const gp_Vec d1(at[corner(q, 0)], at[corner(q, 2)]), d2(at[corner(q, 1)], at[corner(q, 3)]);
            gp_XYZ c(0, 0, 0);
            for (int k = 0; k < 4; ++k) c += at[corner(q, k)].XYZ() / 4;
            gp_Pnt on;
            const gp_Vec n = outward(gp_Pnt(c), on);
            if (on.Distance(gp_Pnt(c)) > 0.25 * std::max(d1.Magnitude(), d2.Magnitude()) || n.Dot(d1.Crossed(d2)) >= 0) continue;
            std::reverse(p.v.begin(), p.v.end());
            for (uint32_t i : p.v) {
                gp_Vec vn = outward(at[pt[i]], on);
                if (vn.Magnitude() < 1e-9) vn = n;
                if (vn.Magnitude() < 1e-12) continue;
                vn.Normalize();
                m.verts[i].n[0] = vn.X(); m.verts[i].n[1] = vn.Y(); m.verts[i].n[2] = vn.Z();
            }
        }
    }
    auto find = [](std::vector<int>& par, int a) { while (par[a] != a) a = par[a] = par[par[a]]; return a; };

    // Faces that unwrap together: the pieces of one named face on one surface.
    std::vector<int> group(nf);
    std::iota(group.begin(), group.end(), 0);
    for (int i = 0; i < nf; ++i)
        for (int j = 0; j < i; ++j)
            if (group[j] == j && build.faces[i].root == build.faces[j].root && sameSurface(build.faces[i].face, build.faces[j].face)) { group[i] = j; break; }
    std::map<int, std::vector<int>> quadsOf;
    for (int q = 0; q < nq; ++q) quadsOf[group[m.polys[q].face]].push_back(q);

    // Mesh edges with the same group on both sides: the two quads and the side of each.
    struct Inner { int q[2], k[2]; };
    std::vector<Inner> inner;
    std::vector<std::vector<int>> innerOf(nq);
    {
        std::map<std::array<int, 3>, std::vector<std::pair<int, int>>> uses;
        for (int q = 0; q < nq; ++q) for (int k = 0; k < 4; ++k) { const auto e = std::minmax(corner(q, k), corner(q, k + 1)); uses[{group[m.polys[q].face], e.first, e.second}].push_back({q, k}); }
        for (const auto& [e, u] : uses) if (u.size() == 2 && u[0].first != u[1].first) {
            innerOf[u[0].first].push_back((int)inner.size()); innerOf[u[1].first].push_back((int)inner.size());
            inner.push_back({{u[0].first, u[1].first}, {u[0].second, u[1].second}});
        }
    }
    std::vector<char> cut(inner.size(), 0);
    std::vector<std::array<std::array<double, 2>, 4>> flat(nq);
    std::vector<gp_Pnt> mid(nq);
    for (int q = 0; q < nq; ++q) { gp_XYZ s(0, 0, 0); for (int k = 0; k < 4; ++k) s += at[corner(q, k)].XYZ(); mid[q] = gp_Pnt(s / 4); }
    // Corner c of inner edge e's first end on each side: the two quads run along it in opposite or the same direction.
    auto sides = [&](const Inner& e, int c[2][2]) {
        for (int s = 0; s < 2; ++s) { c[s][0] = e.q[s] * 4 + e.k[s]; c[s][1] = e.q[s] * 4 + (e.k[s] + 1) % 4; }
        if (corner(e.q[0], e.k[0]) != corner(e.q[1], e.k[1])) std::swap(c[1][0], c[1][1]);
    };
    auto flatAt = [&](int c) -> std::array<double, 2>& { return flat[c / 4][c % 4]; };

    std::vector<std::vector<int>> loose; // pieces to cut open and flatten
    for (auto& [gi, quads] : quadsOf) {
        BRepAdaptor_Surface s(build.faces[gi].face, true);
        // Every point has to be on the surface (a strip's quads can span faces of different surfaces).
        gp_Pnt lo = at[corner(quads[0], 0)], hi = lo;
        for (int q : quads) for (int k = 0; k < 4; ++k) { const gp_Pnt& p = at[corner(q, k)]; lo = gp_Pnt(std::min(lo.X(), p.X()), std::min(lo.Y(), p.Y()), std::min(lo.Z(), p.Z())); hi = gp_Pnt(std::max(hi.X(), p.X()), std::max(hi.Y(), p.Y()), std::max(hi.Z(), p.Z())); }
        const double near = std::max(5e-6, 1e-5 * lo.Distance(hi));
        auto off = [&](const gp_Pnt& p) {
            switch (s.GetType()) {
            case GeomAbs_Plane: return s.Plane().Distance(p);
            case GeomAbs_Cylinder: return std::abs(gp_Lin(s.Cylinder().Axis()).Distance(p) - s.Cylinder().Radius());
            case GeomAbs_Cone: { double u, v; ElSLib::Parameters(s.Cone(), p, u, v); return ElSLib::Value(u, v, s.Cone()).Distance(p); }
            case GeomAbs_Sphere: return std::abs(s.Sphere().Location().Distance(p) - s.Sphere().Radius());
            default: return 1e300;
            }
        };
        bool exact = true;
        for (int q : quads) for (int k = 0; k < 4 && exact; ++k) exact = off(at[corner(q, k)]) < near;
        std::vector<int> sector(quads.size(), 0);
        if (exact && s.GetType() == GeomAbs_Plane) {
            for (int q : quads) for (int k = 0; k < 4; ++k) ElSLib::Parameters(s.Plane(), at[corner(q, k)], flat[q][k][0], flat[q][k][1]);
        } else if (exact && s.GetType() == GeomAbs_Sphere) {
            const gp_Pnt c = s.Sphere().Location();
            const double R = s.Sphere().Radius();
            auto dirTo = [&](const gp_Pnt& p) { return gp_Vec(c, p) / std::max(c.Distance(p), 1e-12); };
            // Where the ball's two discs meet: the great circle along mesh edges that crosses the least of them. A piece
            // reaching no further than 100 degrees from its middle is one disc.
            gp_Vec axis(0, 0, 0);
            for (int q : quads) {
                const double a = 0.5 * gp_Vec(at[corner(q, 0)], at[corner(q, 2)]).Crossed(gp_Vec(at[corner(q, 1)], at[corner(q, 3)])).Magnitude();
                axis += dirTo(mid[q]) * a;
            }
            bool one = axis.Magnitude() > 1e-9 * R * R;
            if (one) { axis.Normalize(); for (int q : quads) for (int k = 0; k < 4; ++k) if (axis.Dot(dirTo(at[corner(q, k)])) < std::cos(100 * kPi / 180)) one = false; }
            if (!one) {
                std::vector<gp_Vec> tries;
                std::set<Key> tried;
                auto tryAxis = [&](gp_Vec a) {
                    if (a.Magnitude() < 1e-9) return;
                    a.Normalize();
                    if (a.Z() < -1e-9 || (std::abs(a.Z()) <= 1e-9 && (a.Y() < -1e-9 || (std::abs(a.Y()) <= 1e-9 && a.X() < 0)))) a.Reverse();
                    if (tried.insert({std::llround(a.X() * 1e4), std::llround(a.Y() * 1e4), std::llround(a.Z() * 1e4)}).second) tries.push_back(a);
                };
                tryAxis(gp_Vec(s.Sphere().Position().Direction()));
                std::vector<const Inner*> mine;
                for (const Inner& e : inner) if (group[m.polys[e.q[0]].face] == gi) mine.push_back(&e);
                const size_t step = mine.size() / 800 + 1;
                for (size_t i = 0; i < mine.size(); i += step) tryAxis(dirTo(at[corner(mine[i]->q[0], mine[i]->k[0])]).Crossed(dirTo(at[corner(mine[i]->q[0], mine[i]->k[0] + 1)])));
                double best = 1e300;
                for (const gp_Vec& a : tries) {
                    double cost = 0;
                    for (const Inner* e : mine) if ((a.Dot(gp_Vec(c, mid[e->q[0]])) > 0) != (a.Dot(gp_Vec(c, mid[e->q[1]])) > 0)) cost += at[corner(e->q[0], e->k[0])].Distance(at[corner(e->q[0], e->k[0] + 1)]);
                    if (cost < best * (1 - 1e-6)) { best = cost; axis = a; }
                }
            }
            for (size_t i = 0; i < quads.size(); ++i) {
                sector[i] = !one && axis.Dot(gp_Vec(c, mid[quads[i]])) <= 0;
                const gp_Ax2 frame(c, gp_Dir(sector[i] ? -axis : axis));
                for (int k = 0; k < 4; ++k) {
                    const gp_Vec d = dirTo(at[corner(quads[i], k)]);
                    const double th = std::acos(std::clamp(d.Dot(gp_Vec(frame.Direction())), -1.0, 1.0)), x = d.Dot(gp_Vec(frame.XDirection())), y = d.Dot(gp_Vec(frame.YDirection())), l = std::hypot(x, y);
                    flat[quads[i]][k] = l < 1e-12 ? std::array<double, 2>{0, 0} : std::array<double, 2>{R * th * x / l, R * th * y / l};
                }
            }
        } else if (exact) { // a cylinder or cone: each quad by its own angle
            const bool cone = s.GetType() == GeomAbs_Cone;
            auto params = [&](const gp_Pnt& p, double& u, double& v) { if (cone) ElSLib::Parameters(s.Cone(), p, u, v); else ElSLib::Parameters(s.Cylinder(), p, u, v); };
            const double turn = 2 * kPi;
            auto radius = [&](const gp_Pnt& p) { return gp_Lin(cone ? s.Cone().Axis() : s.Cylinder().Axis()).Distance(p); };
            struct Q { double u, v, cu[4], cv[4]; };
            std::vector<Q> ps(quads.size());
            for (size_t i = 0; i < quads.size(); ++i) {
                Q& q = ps[i];
                params(mid[quads[i]], q.u, q.v);
                for (int k = 0; k < 4; ++k) {
                    const gp_Pnt& p = at[corner(quads[i], k)];
                    params(p, q.cu[k], q.cv[k]);
                    if (radius(p) < 1e-7) q.cu[k] = q.u; // a cone's tip has no angle
                    q.cu[k] += turn * std::round((q.u - q.cu[k]) / turn);
                }
            }
            // Where no quad goes round, there's nothing to cut: the turn starts in that gap. Else at the angle nearest the
            // surface's own start that the fewest quads lie across.
            std::vector<std::pair<double, double>> spans;
            for (const Q& q : ps) { double a = *std::min_element(q.cu, q.cu + 4), b = *std::max_element(q.cu, q.cu + 4); const double n = std::floor(a / turn) * turn; spans.push_back({a - n, b - n}); }
            std::sort(spans.begin(), spans.end());
            double start = 0, covered = spans[0].second;
            bool gap = false;
            for (size_t i = 0; i <= spans.size() && !gap; ++i) { // the first one again, a turn on, closes the circle
                const double a = i < spans.size() ? spans[i].first : spans[0].first + turn;
                if (a > covered + 1e-6) {
                    double past = covered; // a quad across the turn's end may cover this gap from the other side
                    for (const auto& sp : spans) past = std::max(past, std::min(a, sp.second - turn));
                    if (i == spans.size()) past = covered;
                    if (a > past + 1e-6) { gap = true; start = (past + a) / 2; }
                }
                if (i < spans.size()) covered = std::max(covered, spans[i].second);
            }
            if (!gap) {
                std::vector<double> tries{0};
                for (const Q& q : ps) for (double u : q.cu) { u -= std::floor(u / turn) * turn; tries.push_back(u); }
                std::sort(tries.begin(), tries.end());
                tries.erase(std::unique(tries.begin(), tries.end(), [](double a, double b) { return b - a < 1e-6; }), tries.end());
                double best = 1e300;
                for (double u : tries) {
                    double cost = std::min(u, turn - u) / kPi;
                    for (const Q& q : ps) {
                        const double a = *std::min_element(q.cu, q.cu + 4), b = *std::max_element(q.cu, q.cu + 4), w = u + turn * std::ceil((a + 1e-6 - u) / turn);
                        if (w < b - 1e-6) cost += 10;
                    }
                    if (cost < best - 1e-9) { best = cost; start = u; }
                }
            }
            std::vector<double> cuts; // seams drawn by hand, from the turn's start
            if (grids[gi].feature) for (double deg : grids[gi].feature->extraSeamsDeg) { const double u = (deg - grids[gi].feature->seamDeg) * kPi / 180 - start; cuts.push_back(u - std::floor(u / turn) * turn); }
            for (size_t i = 0; i < quads.size(); ++i) {
                Q& q = ps[i];
                const double was = q.u;
                q.u = start + (was - start) - turn * std::floor((was - start) / turn);
                for (double c : cuts) if (q.u - start > c) ++sector[i];
                for (int k = 0; k < 4; ++k) {
                    const double u = q.cu[k] + turn * std::round((q.u - was) / turn);
                    if (cone) {
                        const double sa = std::sin(std::abs(s.Cone().SemiAngle())), rho = radius(at[corner(quads[i], k)]) / sa;
                        flat[quads[i]][k] = {rho * std::cos((u - start) * sa), rho * std::sin((u - start) * sa)};
                    } else flat[quads[i]][k] = {s.Cylinder().Radius() * u, q.cv[k]};
                }
            }
        } else {
            grids[gi].developable = false;
            std::vector<char> seen(nq, 1);
            for (int q : quads) seen[q] = 0;
            for (int q0 : quads) {
                if (seen[q0]) continue;
                std::vector<int> piece{q0};
                seen[q0] = 1;
                for (size_t i = 0; i < piece.size(); ++i) for (int e : innerOf[piece[i]]) for (int q : inner[e].q) if (!seen[q]) { seen[q] = 1; piece.push_back(q); }
                loose.push_back(piece);
            }
            continue;
        }
        std::map<int, int> sec;
        for (size_t i = 0; i < quads.size(); ++i) sec[quads[i]] = sector[i];
        for (size_t e = 0; e < inner.size(); ++e) {
            if (!sec.count(inner[e].q[0]) || !sec.count(inner[e].q[1])) continue;
            int c[2][2];
            sides(inner[e], c);
            cut[e] = sec[inner[e].q[0]] != sec[inner[e].q[1]];
            for (int k = 0; k < 2; ++k) if (std::hypot(flatAt(c[0][k])[0] - flatAt(c[1][k])[0], flatAt(c[0][k])[1] - flatAt(c[1][k])[1]) > 1e-6) cut[e] = 1;
        }
        // The diagonal that keeps both halves unfolded.
        for (int q : quads) {
            const auto f = flat[q];
            const double a = triArea2(f[0].data(), f[1].data(), f[2].data()), b = triArea2(f[0].data(), f[2].data(), f[3].data());
            const double c = triArea2(f[1].data(), f[2].data(), f[3].data()), d = triArea2(f[1].data(), f[3].data(), f[0].data());
            if (a * b > 0 || c * d <= 0) continue;
            Poly& p = m.polys[q];
            std::rotate(p.v.begin(), p.v.begin() + 1, p.v.end());
            std::rotate(flat[q].begin(), flat[q].begin() + 1, flat[q].end());
            for (int e : innerOf[q]) for (int s2 = 0; s2 < 2; ++s2) if (inner[e].q[s2] == q) inner[e].k[s2] = (inner[e].k[s2] + 3) % 4;
        }
    }

    while (!loose.empty()) {
        const std::vector<int> piece = loose.back();
        loose.pop_back();
        std::map<int, int> slot;
        for (int q : piece) slot.insert({q, (int)slot.size()});
        std::vector<int> es;
        for (int q : piece) for (int e : innerOf[q]) if (inner[e].q[0] == q && slot.count(inner[e].q[1])) es.push_back(e);
        // Distances over the piece, from quad to quad.
        auto spread = [&](int from, std::set<int>* tree) {
            std::map<int, double> dist;
            std::set<std::tuple<double, int, int>> todo{{0.0, from, -1}};
            while (!todo.empty()) {
                const auto [d, q, by] = *todo.begin();
                todo.erase(todo.begin());
                if (!dist.insert({q, d}).second) continue;
                if (tree && by >= 0) tree->insert(by);
                for (int e : innerOf[q]) { const int o = inner[e].q[0] == q ? inner[e].q[1] : inner[e].q[0]; if (slot.count(o) && !dist.count(o)) todo.insert({d + mid[q].Distance(mid[o]), o, e}); }
            }
            return dist;
        };
        auto far = [](const std::map<int, double>& d) { int best = d.begin()->first; double v = -1; for (const auto& [q, x] : d) if (x > v) { v = x; best = q; } return best; };
        auto halve = [&] {
            const int a = far(spread(piece[0], nullptr));
            const auto da = spread(a, nullptr);
            const int b = far(da);
            const auto db = spread(b, nullptr);
            std::vector<int> x, y;
            for (int q : piece) { const bool isB = q == b || (q != a && db.at(q) < da.at(q)); (isB ? y : x).push_back(q); }
            for (int e : es) if ((std::find(x.begin(), x.end(), inner[e].q[0]) == x.end()) != (std::find(x.begin(), x.end(), inner[e].q[1]) == x.end())) cut[e] = 1;
            loose.push_back(x);
            loose.push_back(y);
        };
        // Opened to a disc: the edges no shortest path crosses, less the dead ends. They meet opposite the start, which
        // is the quad furthest from where the seam should be: the part's +X side.
        std::map<int, int> degree;
        std::set<int> rim;
        {
            std::map<std::pair<int, int>, int> uses;
            for (int q : piece) for (int k = 0; k < 4; ++k) ++uses[std::minmax(corner(q, k), corner(q, k + 1))];
            for (const auto& [e, n] : uses) if (n == 1) { rim.insert(e.first); rim.insert(e.second); }
        }
        if (rim.empty() && piece.size() > 1) { halve(); continue; }
        int from = piece[0];
        for (int q : piece) if (mid[q].X() < mid[from].X() - 1e-7 || (std::abs(mid[q].X() - mid[from].X()) <= 1e-7 && mid[q].Y() < mid[from].Y() - 1e-7)) from = q;
        std::set<int> tree, open;
        spread(from, &tree);
        for (int e : es) if (!tree.count(e)) open.insert(e);
        auto ends = [&](int e) { return std::pair<int, int>(corner(inner[e].q[0], inner[e].k[0]), corner(inner[e].q[0], inner[e].k[0] + 1)); };
        for (int e : open) { ++degree[ends(e).first]; ++degree[ends(e).second]; }
        for (bool more = true; more;) {
            more = false;
            for (auto it = open.begin(); it != open.end();) {
                const auto [a, b] = ends(*it);
                if ((degree[a] == 1 && !rim.count(a)) || (degree[b] == 1 && !rim.count(b))) { --degree[a]; --degree[b]; it = open.erase(it); more = true; } else ++it;
            }
        }
        std::vector<int> par(piece.size() * 4);
        std::iota(par.begin(), par.end(), 0);
        auto local = [&](int c) { return slot[c / 4] * 4 + c % 4; };
        for (int e : es) {
            if (open.count(e)) continue;
            int c[2][2];
            sides(inner[e], c);
            for (int k = 0; k < 2; ++k) par[find(par, local(c[0][k]))] = find(par, local(c[1][k]));
        }
        std::map<int, int> vertOf;
        std::vector<gp_Pnt> pts;
        std::vector<std::array<int, 3>> tris;
        std::vector<std::array<int, 4>> vs(piece.size());
        for (int q : piece) {
            const int i = slot[q];
            for (int k = 0; k < 4; ++k) {
                auto [it, fresh] = vertOf.insert({find(par, i * 4 + k), (int)pts.size()});
                if (fresh) pts.push_back(at[corner(q, k)]);
                vs[i][k] = it->second;
            }
            tris.push_back({vs[i][0], vs[i][1], vs[i][2]});
            tris.push_back({vs[i][0], vs[i][2], vs[i][3]});
        }
        std::vector<std::array<double, 2>> f;
        flattenConformal(pts, tris, f);
        if (piece.size() > 1 && !flatOk(pts, tris, f)) { halve(); continue; }
        for (int q : piece) for (int k = 0; k < 4; ++k) flat[q][k] = f[vs[slot[q]][k]];
        for (int e : es) cut[e] = open.count(e) > 0;
    }

    // The edges as the mesh divides them: every mesh point on a kernel edge, in order along it.
    edges.assign(e2f.Extent(), {});
    for (int e = 1; e <= e2f.Extent(); ++e) {
        EdgeData& d = edges[e - 1];
        d.edge = TopoDS::Edge(e2f.FindKey(e).Oriented(TopAbs_FORWARD));
        for (TopTools_ListOfShape::Iterator it(e2f(e)); it.More(); it.Next()) { const int f = faceIndex(it.Value()); if (f >= 0 && std::find(d.faces.begin(), d.faces.end(), f) == d.faces.end()) d.faces.push_back(f); }
        TopoDS_Vertex vf, vl;
        TopExp::Vertices(d.edge, vf, vl);
        const gp_Pnt pf = BRep_Tool::Pnt(vf), pl = BRep_Tool::Pnt(vl);
        d.degenerate = BRep_Tool::Degenerated(d.edge);
        double t0, t1;
        Handle(Geom_Curve) curve = d.degenerate ? Handle(Geom_Curve)() : BRep_Tool::Curve(d.edge, t0, t1);
        if (curve.IsNull()) { d.pts = {pf, pl}; continue; }
        d.isLine = BRepAdaptor_Curve(d.edge).GetType() == GeomAbs_Line;
        Bnd_Box box;
        BRepBndLib::Add(d.edge, box);
        const double tol = 5e-6;
        box.Enlarge(tol);
        std::vector<std::pair<double, gp_Pnt>> on;
        for (const gp_Pnt& p : at) {
            if (box.IsOut(p)) continue;
            GeomAPI_ProjectPointOnCurve pr(p, curve, t0, t1);
            if (pr.NbPoints() && pr.LowerDistance() < tol) on.push_back({pr.LowerDistanceParameter(), p});
            else if (!vf.IsSame(vl) && p.Distance(pf) < tol) on.push_back({t0, p});
            else if (!vf.IsSame(vl) && p.Distance(pl) < tol) on.push_back({t1, p});
        }
        std::sort(on.begin(), on.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
        if (vf.IsSame(vl)) {
            if (on.size() < 3) { on.clear(); for (int k = 0; k < 8; ++k) { const double t = t0 + (t1 - t0) * k / 8; on.push_back({t, curve->Value(t)}); } }
            on.push_back(on.front());
        } else {
            if (on.empty() || on.front().second.Distance(pf) > tol) on.insert(on.begin(), {t0, pf});
            if (on.back().second.Distance(pl) > tol) on.push_back({t1, pl});
        }
        for (const auto& [t, p] : on) { d.ts.push_back(t); d.pts.push_back(p); }
    }

    // Normals: a face's own, except that where two faces meet without a crease they share one.
    std::vector<int> same(m.verts.size());
    std::iota(same.begin(), same.end(), 0);
    {
        std::map<std::pair<int, std::string>, std::vector<int>> vertsAt; // at a point, a named face's vertices
        for (const Poly& p : m.polys) for (uint32_t v : p.v) vertsAt[{pt[v], build.faces[p.face].root}].push_back((int)v);
        for (const EdgeData& d : edges) {
            if (d.faces.size() != 2 || d.degenerate || !tangentEdge(d)) continue;
            for (const gp_Pnt& p : d.pts) {
                auto id = ids.find(keyAt(p.X(), p.Y(), p.Z()));
                if (id == ids.end()) continue;
                int first = -1;
                for (int f : d.faces) if (auto it = vertsAt.find({id->second, build.faces[f].root}); it != vertsAt.end()) for (int v : it->second) { if (first < 0) first = v; same[find(same, v)] = find(same, first); }
            }
        }
    }
    std::vector<gp_XYZ> normal(m.verts.size(), gp_XYZ(0, 0, 0));
    for (size_t i = 0; i < m.verts.size(); ++i) normal[find(same, (int)i)] += gp_XYZ(m.verts[i].n[0], m.verts[i].n[1], m.verts[i].n[2]);

    // One vertex per point of an island, two along its seams.
    std::vector<int> cornerOf(nq * 4), islandOf(nq);
    std::iota(cornerOf.begin(), cornerOf.end(), 0);
    std::iota(islandOf.begin(), islandOf.end(), 0);
    for (size_t e = 0; e < inner.size(); ++e) {
        int c[2][2];
        sides(inner[e], c);
        if (cut[e]) {
            const gp_Pnt &a = at[corner(c[0][0] / 4, c[0][0] % 4)], &b = at[corner(c[0][1] / 4, c[0][1] % 4)];
            m.cutSegs.push_back({a.X(), a.Y(), a.Z(), b.X(), b.Y(), b.Z()});
            continue;
        }
        for (int k = 0; k < 2; ++k) cornerOf[find(cornerOf, c[0][k])] = find(cornerOf, c[1][k]);
        islandOf[find(islandOf, inner[e].q[0])] = find(islandOf, inner[e].q[1]);
    }
    std::map<int, int> islandAt;
    std::map<int, uint32_t> vertAt;
    std::vector<Vert> verts;
    m.idx.clear(); m.triFace.clear(); m.triIsland.clear(); m.triCell.clear(); m.islands.clear();
    for (int q = 0; q < nq; ++q) {
        Poly& p = m.polys[q];
        auto [isl, newIsland] = islandAt.insert({find(islandOf, q), (int)m.islands.size()});
        if (newIsland) { Island is; is.face = group[p.face]; is.id = build.faces[group[p.face]].id; m.islands.push_back(is); }
        for (int k = 0; k < 4; ++k) {
            auto [it, fresh] = vertAt.insert({find(cornerOf, q * 4 + k), (uint32_t)verts.size()});
            if (fresh) {
                Vert v = m.verts[p.v[k]];
                const gp_XYZ& n = normal[find(same, (int)p.v[k])];
                if (n.Modulus() > 1e-9) { v.n[0] = n.X() / n.Modulus(); v.n[1] = n.Y() / n.Modulus(); v.n[2] = n.Z() / n.Modulus(); }
                v.flat[0] = flat[q][k][0]; v.flat[1] = flat[q][k][1];
                verts.push_back(v);
            }
            p.v[k] = it->second;
        }
        for (int k : {0, 1, 2, 0, 2, 3}) m.idx.push_back(p.v[k]);
        for (int k = 0; k < 2; ++k) { m.triFace.push_back(p.face); m.triIsland.push_back(isl->second); m.triCell.push_back(-1); }
    }
    m.verts = std::move(verts);
    std::map<std::string, int> count, number;
    for (const Island& is : m.islands) ++count[is.id];
    for (Island& is : m.islands) if (count[is.id] > 1) { const std::string id = is.id; is.id = id + "#" + std::to_string(++number[id]); }

    orientIslands();
    relaxCurved();
    // Islands without a direction of their own lie as their smallest box does, so they pack well.
    for (int i = 0; i < (int)m.islands.size(); ++i) {
        if (grids[m.islands[i].face].type == Surf::Plane || grids[m.islands[i].face].type == Surf::Cylinder) { if (grids[m.islands[i].face].developable) continue; }
        std::set<uint32_t> vs;
        for (size_t t = 0; t < m.triIsland.size(); ++t) if (m.triIsland[t] == i) vs.insert(&m.idx[t * 3], &m.idx[t * 3] + 3);
        double best = 1e300, turn = 0;
        for (int deg = 0; deg < 180; ++deg) {
            const double c = std::cos(deg * kPi / 180), s = std::sin(deg * kPi / 180);
            double x0 = 1e300, x1 = -1e300, y0 = 1e300, y1 = -1e300;
            for (uint32_t v : vs) { const double* f = m.verts[v].flat; const double x = c * f[0] - s * f[1], y = s * f[0] + c * f[1]; x0 = std::min(x0, x); x1 = std::max(x1, x); y0 = std::min(y0, y); y1 = std::max(y1, y); }
            const double area = (x1 - x0) * (y1 - y0) * (x1 - x0 >= y1 - y0 ? 1 : 1.001); // lying down, so shelves stay low
            if (area < best * (deg ? 0.999 : 1)) { best = area; turn = deg * kPi / 180; }
        }
        if (turn != 0) transformIsland(m, i, std::cos(turn), std::sin(turn), 0, 0, false);
    }
    applyHinges();
    // Seams inside a face are the mesh's own (cutSegs), not where the kernel happened to open or split the surface.
    for (EdgeInfo& e : m.edges) if (e.wallSeam) e.seam = false;
    pack();
    if (!m.atlas) return false;
    faceStats();
    return true;
}
} // namespace

bool unwrapLayoutMesh(const Build& build, GameMesh& mesh) {
    Builder b{build.resolved, build};
    b.m = std::move(mesh);
    b.m.pxPerMeter = build.resolved.pxPerMeter;
    b.m.ok = false;
    const bool survived = guardedCall([](void* p) {
        Builder* bb = (Builder*)p;
        try { bb->m.ok = bb->unwrapLayout(); } catch (const Standard_Failure&) { bb->m.ok = false; }
    }, &b);
    mesh = std::move(b.m);
    mesh.ok = mesh.ok && survived;
    return mesh.ok;
}

GameMesh buildMesh(const Part& part, const Build& build) {
    (void)part; // the build carries the evaluated copy, so expressions can't disagree with the geometry
    Builder b{build.resolved, build};
    b.m.pxPerMeter = build.resolved.pxPerMeter;
    bool survived = guardedCall([](void* p) {
        Builder* bb = (Builder*)p;
        try {
            bb->run();
        } catch (const Standard_Failure& e) {
            bb->m.ok = false;
            bb->m.issues.push_back({Issue::Error, std::string("Kernel error while meshing: ") + e.GetMessageString()});
        }
    }, &b);
    if (!survived) {
        b.m.ok = false;
        b.m.issues.push_back({Issue::Error, "Meshing crashed on this edit, so it was rejected."});
    }
    b.m.skeleton = build.skeleton;
    return std::move(b.m);
}

MeshCheck checkMesh(const Part& part, const GameMesh& m) {
    MeshCheck r;
    auto weld = [](const Vert& v) { return std::array<long long, 3>{std::llround(v.p[0] * 1e6), std::llround(v.p[1] * 1e6), std::llround(v.p[2] * 1e6)}; };
    // Points meet within a body, never between a surface body and what it lies on.
    std::map<std::pair<int, std::array<long long, 3>>, int> ids;
    auto sheetOf = [&](size_t t) { const int f = t < m.triFace.size() ? m.triFace[t] : -1; return f >= 0 && f < (int)m.faces.size() ? m.faces[f].sheet : 0; };
    auto idOf = [&](uint32_t v, int sheet) { const auto k = std::make_pair(sheet, weld(m.verts[v])); auto it = ids.find(k); if (it != ids.end()) return it->second; int n = (int)ids.size(); ids[k] = n; return n; };
    std::map<std::pair<int, int>, std::pair<int, int>> count; // low-high -> forward, backward
    (void)part;
    double vol = 0;
    const size_t nt = m.idx.size() / 3;
    for (size_t t = 0; t < nt; ++t) {
        const Vert& A = m.verts[m.idx[t * 3]]; const Vert& B = m.verts[m.idx[t * 3 + 1]]; const Vert& C = m.verts[m.idx[t * 3 + 2]];
        const int sheet = sheetOf(t);
        int a = idOf(m.idx[t * 3], sheet), b = idOf(m.idx[t * 3 + 1], sheet), c = idOf(m.idx[t * 3 + 2], sheet);
        int e[3][2] = {{a, b}, {b, c}, {c, a}};
        // Corners that merge at weld precision collapse the triangle, so it adds no edges at all.
        bool collapsed = a == b || b == c || c == a;
        for (auto& p : e) {
            if (collapsed) break;
            auto key = std::minmax(p[0], p[1]);
            auto& ent = count[{key.first, key.second}];
            (p[0] < p[1] ? ent.first : ent.second)++;
        }
        vol += (A.p[0] * (B.p[1] * C.p[2] - B.p[2] * C.p[1]) - A.p[1] * (B.p[0] * C.p[2] - B.p[2] * C.p[0]) + A.p[2] * (B.p[0] * C.p[1] - B.p[1] * C.p[0])) / 6.0;
        if (!m.faces.empty() && m.faces[m.triFace[t]].developable)
            r.maxDensityError = std::max(r.maxDensityError, triLengthError(A, B, C, m.atlas, m.pxPerMeter));
    }
    std::vector<std::array<long long, 3>> keyOf(ids.size());
    for (const auto& [k, id] : ids) keyOf[id] = k.second;
    // Pieces of surface bodies' open edges, by their welded ends: a mesh edge on one has a single triangle on purpose.
    std::set<std::pair<int, int>> boundary;
    for (const EdgeInfo& e : m.edges) {
        if (!e.open) continue;
        r.hasSurfaces = true;
        std::set<int> sheets; // the surface bodies with that face
        for (const FaceStat& f : m.faces) if (e.key == edgeKey(f.root, kOpenEdgeSide)) sheets.insert(f.sheet);
        for (int sheet : sheets) for (size_t i = 0; i + 1 < e.poly.size(); ++i) {
            auto at = [&](const std::array<double, 3>& p) {
                const std::array<long long, 3> k{std::llround(p[0] * 1e6), std::llround(p[1] * 1e6), std::llround(p[2] * 1e6)};
                auto it = ids.find({sheet, k});
                return it == ids.end() ? -1 : it->second;
            };
            const int a = at(e.poly[i]), b = at(e.poly[i + 1]);
            if (a >= 0 && b >= 0) boundary.insert(std::minmax(a, b));
        }
    }
    for (const auto& [k, c] : count) {
        int total = c.first + c.second;
        if (total == 1 && boundary.count(k)) { r.boundaryEdges++; continue; }
        if (total == 1 && r.openSamples.size() < 4) {
            const auto& a = keyOf[k.first]; const auto& b = keyOf[k.second];
            r.openSamples.push_back({a[0] * 1e-6, a[1] * 1e-6, a[2] * 1e-6, b[0] * 1e-6, b[1] * 1e-6, b[2] * 1e-6});
        }
        if (total > 2 && r.nonManifoldSamples.size() < 4) {
            const auto& a = keyOf[k.first]; const auto& b = keyOf[k.second];
            r.nonManifoldSamples.push_back({a[0] * 1e-6, a[1] * 1e-6, a[2] * 1e-6, b[0] * 1e-6, b[1] * 1e-6, b[2] * 1e-6});
        }
        if (total == 2 && c.first != 1 && r.flippedSamples.size() < 200) {
            const auto& a = keyOf[k.first]; const auto& b = keyOf[k.second];
            r.flippedSamples.push_back({a[0] * 1e-6, a[1] * 1e-6, a[2] * 1e-6, b[0] * 1e-6, b[1] * 1e-6, b[2] * 1e-6});
        }
        if (total == 1) r.openEdges++;
        else if (total > 2) r.nonManifoldEdges++;
        else if (c.first != 1) r.flippedEdges++;
    }
    r.volume = vol;
    // Islands must not touch in the atlas, and no island may overlap itself.
    for (size_t i = 0; i < m.islands.size(); ++i)
        for (size_t j = i + 1; j < m.islands.size(); ++j) {
            const Island& a = m.islands[i]; const Island& b = m.islands[j];
            if (a.px < b.px + b.pw && b.px < a.px + a.pw && a.py < b.py + b.ph && b.py < a.py + a.ph) r.islandOverlaps++;
        }
    if (nt < 3000)
        for (size_t t = 0; t < nt; ++t) {
            const double* A[3] = {m.verts[m.idx[t * 3]].uv, m.verts[m.idx[t * 3 + 1]].uv, m.verts[m.idx[t * 3 + 2]].uv};
            for (size_t u = t + 1; u < nt; ++u) {
                if (m.triIsland[u] != m.triIsland[t]) continue;
                const double* B[3] = {m.verts[m.idx[u * 3]].uv, m.verts[m.idx[u * 3 + 1]].uv, m.verts[m.idx[u * 3 + 2]].uv};
                if (triOverlap(A, B)) {
                    double depth = overlapDepth(A, B) * m.atlas;
                    if (depth > r.overlapDepthPx) {
                        char buf[240];
                        std::snprintf(buf, sizeof(buf), "island %s on %s, triangles %zu and %zu, areas %.2f and %.2f px, depth %.3f px", m.islands[m.triIsland[t]].id.c_str(), m.faces[m.triFace[t]].surface.c_str(), t, u,
                                      0.5 * std::abs(triArea2(A[0], A[1], A[2])) * m.atlas * m.atlas, 0.5 * std::abs(triArea2(B[0], B[1], B[2])) * m.atlas * m.atlas, depth);
                        r.overlapSample = buf;
                        r.overlapDepthPx = depth;
                    }
                    r.uvOverlaps++;
                }
            }
        }
    return r;
}

std::vector<TopoStat> topologyQuality(const GameMesh& m) {
    std::vector<TopoStat> out(m.faces.size());
    // Points are the same where their positions are (a face's islands each have their own copies along seams).
    std::map<std::array<long long, 3>, int> ids;
    auto idOf = [&](uint32_t v) {
        const Vert& p = m.verts[v];
        const std::array<long long, 3> k{std::llround(p.p[0] * 1e7), std::llround(p.p[1] * 1e7), std::llround(p.p[2] * 1e7)};
        auto it = ids.find(k);
        if (it != ids.end()) return it->second;
        const int n = (int)ids.size();
        ids[k] = n;
        return n;
    };
    std::vector<std::vector<int>> byFace(m.faces.size());
    for (size_t i = 0; i < m.polys.size(); ++i) if (m.polys[i].face >= 0 && m.polys[i].face < (int)m.faces.size()) byFace[m.polys[i].face].push_back((int)i);
    for (size_t f = 0; f < m.faces.size(); ++f) {
        TopoStat& s = out[f];
        std::map<int, double> angle; // per point: the face's angle there, as the sum of its polygons' corners
        std::map<int, int> around;
        for (int pi : byFace[f]) {
            const Poly& q = m.polys[pi];
            (q.n == 4 ? s.quads : q.n == 3 ? s.tris : s.ngons)++;
            std::vector<int> id(q.n);
            for (int k = 0; k < q.n; ++k) id[k] = idOf(q.v[k]);
            bool sliver = false;
            for (int k = 0; k < q.n; ++k) {
                const Vert& p = m.verts[q.v[(k + q.n - 1) % q.n]]; const Vert& c = m.verts[q.v[k]]; const Vert& n = m.verts[q.v[(k + 1) % q.n]];
                const gp_Vec a(c.p[0] - p.p[0], c.p[1] - p.p[1], c.p[2] - p.p[2]), b(n.p[0] - c.p[0], n.p[1] - c.p[1], n.p[2] - c.p[2]);
                const double corner = a.Magnitude() > 0 && b.Magnitude() > 0 ? kPi - a.Angle(b) : 0;
                angle[id[k]] += corner;
                around[id[k]]++;
                if (q.n == 4 && corner < 25 * kPi / 180) sliver = true;
            }
            if (sliver) ++s.slivers;
        }
        // The angle asks for angle / 90 degrees polygons; a count within three quarters of that is right (a hexagon's
        // 120 degree corner takes 1 or 2), a whole polygon off is irregular, and nearly two more is a fan.
        for (const auto& [v, count] : around) {
            const double want = std::max(1.0, angle[v] / (kPi / 2));
            s.maxAround = std::max(s.maxAround, count);
            if (std::abs(count - want) > 0.75) ++s.irregular;
            if (count - want >= 1.75) ++s.fans;
        }
    }
    return out;
}

uint64_t meshHash(const GameMesh& m) {
    uint64_t h = 1469598103934665603ULL;
    auto mix = [&](const void* p, size_t n) { const unsigned char* c = (const unsigned char*)p; for (size_t i = 0; i < n; ++i) { h ^= c[i]; h *= 1099511628211ULL; } };
    if (!m.verts.empty()) mix(m.verts.data(), m.verts.size() * sizeof(Vert));
    if (!m.idx.empty()) mix(m.idx.data(), m.idx.size() * sizeof(uint32_t));
    return h;
}

} // namespace anvil
