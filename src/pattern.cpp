// Sketch mirror and patterns, as SolidWorks. A mirror makes plain copies tied to their sources by Symmetric constraints,
// so the solver keeps them mirrored. A pattern stays one object (SkPattern) whose copies are laid out from its sources
// after every solve, like text: the solver never sees them (see solveSketch), so a hundred copies cost nothing there.
#include "model.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <set>

namespace anvil {
namespace {
const double kPi = 3.14159265358979323846;

SkEntity* entityOf(Sketch& s, int id) { for (SkEntity& e : s.entities) if (e.id == id) return &e; return nullptr; }
SkPoint* pointOf(Sketch& s, int id) { for (SkPoint& p : s.points) if (p.id == id) return &p; return nullptr; }

// What a pattern or mirror copies: the curves among ids, then every point they use and the lone points picked.
struct Picked { std::vector<int> points, curves; bool skippedEquation = false, skippedDerived = false; };
Picked pickedOf(const Sketch& s, const std::vector<int>& ids, int skip) {
    Picked out;
    std::set<int> seen;
    auto addPoint = [&](int p) { if (seen.insert(p).second) out.points.push_back(p); };
    for (int id : ids) {
        if (id == skip) continue;
        if (skIsDerivedItem(s, id)) { out.skippedDerived = true; continue; }
        const SkEntity* e = findEntity(s, id);
        if (!e) continue;
        if (e->type == SkType::Equation) { out.skippedEquation = true; continue; }
        if (std::find(out.curves.begin(), out.curves.end(), id) == out.curves.end()) out.curves.push_back(id);
    }
    for (int id : out.curves) for (int p : skCurvePoints(*findEntity(s, id))) addPoint(p);
    for (int id : ids) if (id != skip && !skIsDerivedItem(s, id) && findPoint(s, id)) addPoint(id);
    return out;
}

// A copy of e with its points swapped through `to`.
SkEntity copyCurve(const SkEntity& e, const std::map<int, int>& to, int id) {
    SkEntity k = e;
    k.id = id;
    auto m = [&](int p) { auto it = to.find(p); return it == to.end() ? p : it->second; };
    k.p0 = m(e.p0); k.p1 = e.type == SkType::Circle ? 0 : m(e.p1); k.p2 = e.type == SkType::Arc ? m(e.p2) : 0;
    for (int& c : k.ctrl) c = m(c);
    return k;
}

void eraseCopies(Sketch& s, const std::vector<int>& points, const std::vector<int>& curves) {
    std::set<int> gone(points.begin(), points.end());
    gone.insert(curves.begin(), curves.end());
    s.entities.erase(std::remove_if(s.entities.begin(), s.entities.end(), [&](const SkEntity& e) { return gone.count(e.id) > 0; }), s.entities.end());
    s.points.erase(std::remove_if(s.points.begin(), s.points.end(), [&](const SkPoint& p) { return gone.count(p.id) > 0; }), s.points.end());
    skDropConstraintsOn(s, [&](int id) { return gone.count(id) > 0; });
}

int patternCount(double wanted) { return std::clamp((int)std::lround(wanted), 1, 1000); }
const int kMaxCopies = 1000;

using V3 = std::array<double, 3>;
V3 plus(const V3& a, const V3& b, double by = 1) { return {a[0] + b[0] * by, a[1] + b[1] * by, a[2] + b[2] * by}; }
double dot(const V3& a, const V3& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
V3 cross(const V3& a, const V3& b) { return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]}; }
double size3(const V3& a) { return std::sqrt(dot(a, a)); }
V3 spot3(const SkPoint& p) { return {p.x, p.y, p.z}; }

// A move of the sketch: p' = m p + t. In a flat sketch z stays 0.
struct Xf {
    double m[3][3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
    V3 t = {0, 0, 0};
    V3 of(const V3& p) const {
        V3 q;
        for (int k = 0; k < 3; ++k) q[k] = m[k][0] * p[0] + m[k][1] * p[1] + m[k][2] * p[2] + t[k];
        return q;
    }
};
Xf shifted(double dx, double dy, double dz = 0) { Xf x; x.t = {dx, dy, dz}; return x; }
Xf turnedAbout(double cx, double cy, double radians, double dx = 0, double dy = 0) {
    Xf x;
    const double c = std::cos(radians), s = std::sin(radians);
    x.m[0][0] = c; x.m[0][1] = -s; x.m[1][0] = s; x.m[1][1] = c;
    x.t[0] = cx - c * cx + s * cy + dx; x.t[1] = cy - s * cx - c * cy + dy;
    return x;
}
// Turned about the unit axis k, nothing moved yet.
Xf turning(const V3& k, double c, double s) {
    Xf x;
    const double skew[3][3] = {{0, -k[2], k[1]}, {k[2], 0, -k[0]}, {-k[1], k[0], 0}};
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) x.m[i][j] = (i == j ? c : 0) + s * skew[i][j] + (1 - c) * k[i] * k[j];
    return x;
}
Xf after(const Xf& a, const Xf& b) { // b first, then a
    Xf x;
    for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) { x.m[i][j] = 0; for (int k = 0; k < 3; ++k) x.m[i][j] += a.m[i][k] * b.m[k][j]; }
    x.t = a.of(b.t);
    return x;
}
Xf movedTo(Xf turn, const V3& from, const V3& to) { // the turn made about `from`, which then goes to `to`
    turn.t = {0, 0, 0};
    turn.t = plus(to, turn.of(from), -1);
    return turn;
}

// Where every copy puts each source point, and each source curve's radius, copy by copy (the sources not among them).
struct Layout {
    std::vector<int> keys; // each copy's, as SkPattern::keys
    std::vector<std::vector<V3>> at;
    std::vector<std::vector<double>> radius;
    std::string note; // something left out, said with the pattern
};

// The middle of the box around the sources, circles' full size included.
V3 middleOf(const Sketch& s, const Picked& src) {
    V3 lo = {1e300, 1e300, 1e300}, hi = {-1e300, -1e300, -1e300}, mid = {0, 0, 0};
    auto add = [&](const V3& p) { for (int k = 0; k < 3; ++k) { lo[k] = std::min(lo[k], p[k]); hi[k] = std::max(hi[k], p[k]); } };
    for (int id : src.points) if (const SkPoint* p = findPoint(s, id)) add(spot3(*p));
    for (int id : src.curves) if (const SkEntity* e = findEntity(s, id); e && e->type == SkType::Circle)
        if (const SkPoint* c = findPoint(s, e->p0)) { add({c->x - e->r, c->y - e->r, c->z}); add({c->x + e->r, c->y + e->r, c->z}); }
    for (int k = 0; k < 3; ++k) if (lo[k] <= hi[k]) mid[k] = (lo[k] + hi[k]) / 2;
    return mid;
}

// What copies run along: straight pieces and arcs, end to end. An arc is kept as one, so copies sit exactly on it.
struct Piece {
    double x0 = 0, y0 = 0, x1 = 0, y1 = 0; // its ends
    bool arc = false;
    double cx = 0, cy = 0, r = 0, t0 = 0, t1 = 0; // an arc's, from angle t0 to t1
    double z0 = 0, z1 = 0, cz = 0;         // 3D sketches only, as an arc's plane:
    V3 u = {1, 0, 0}, v = {0, 1, 0};
    bool rough = false;                    // a straight bit of a spline, which runs beside it
    double length() const { return arc ? std::abs(t1 - t0) * r : std::hypot(x1 - x0, y1 - y0, z1 - z0); }
    Piece reversed() const { Piece p = *this; std::swap(p.x0, p.x1); std::swap(p.y0, p.y1); std::swap(p.z0, p.z1); std::swap(p.t0, p.t1); return p; }
};
using Track = std::vector<Piece>;
Track trackOfCurve(const Sketch& s, const SkEntity& e) {
    Track out;
    const SkPoint* c = findPoint(s, e.p0);
    if (!c) return out;
    if (s.space) {
        if (e.type == SkType::Arc) { // the short way from its start to its end
            const SkPoint* a = findPoint(s, e.p1); const SkPoint* b = findPoint(s, e.p2);
            if (!a || !b) return out;
            const V3 o = spot3(*c), from = plus(spot3(*a), o, -1), to = plus(spot3(*b), o, -1), n = cross(from, to);
            const double r = size3(from), up = size3(n);
            if (r < 1e-12 || up < 1e-18) return out;
            Piece p;
            p.arc = true;
            p.cx = o[0]; p.cy = o[1]; p.cz = o[2]; p.r = r;
            p.u = {from[0] / r, from[1] / r, from[2] / r};
            p.v = cross({n[0] / up, n[1] / up, n[2] / up}, p.u);
            p.t0 = 0; p.t1 = std::atan2(up, dot(from, to));
            p.x0 = a->x; p.y0 = a->y; p.z0 = a->z; p.x1 = b->x; p.y1 = b->y; p.z1 = b->z;
            out.push_back(p);
            return out;
        }
        std::vector<V3> line;
        skSpaceOutline(s, e, line);
        for (size_t k = 1; k < line.size(); ++k) {
            Piece p;
            p.x0 = line[k - 1][0]; p.y0 = line[k - 1][1]; p.z0 = line[k - 1][2];
            p.x1 = line[k][0]; p.y1 = line[k][1]; p.z1 = line[k][2];
            p.rough = e.type != SkType::Line;
            if (p.length() > 0) out.push_back(p);
        }
        return out;
    }
    if (e.type == SkType::Arc || e.type == SkType::Circle) {
        Piece p;
        p.arc = true;
        p.cx = c->x; p.cy = c->y; p.r = e.r; p.t0 = 0; p.t1 = 2 * kPi;
        if (e.type == SkType::Arc) {
            const SkPoint* a = findPoint(s, e.p1); const SkPoint* b = findPoint(s, e.p2);
            if (!a || !b) return out;
            p.t0 = std::atan2(a->y - c->y, a->x - c->x); p.t1 = std::atan2(b->y - c->y, b->x - c->x);
            if (p.t1 <= p.t0) p.t1 += 2 * kPi;
            p.x0 = a->x; p.y0 = a->y; p.x1 = b->x; p.y1 = b->y;
        } else { p.x0 = p.x1 = c->x + e.r; p.y0 = p.y1 = c->y; }
        if (e.r > 0) out.push_back(p);
        return out;
    }
    std::vector<std::pair<double, double>> line;
    skOutline(s, e, line);
    for (size_t k = 1; k < line.size(); ++k) {
        Piece p;
        p.x0 = line[k - 1].first; p.y0 = line[k - 1].second; p.x1 = line[k].first; p.y1 = line[k].second;
        p.rough = e.type != SkType::Line;
        if (p.length() > 0) out.push_back(p);
    }
    return out;
}

// What a curve pattern follows, from one of its ends: a path's own curves, or the curves joined end to end through
// `guide`. whole: every curve of the path is in it.
bool trackAlong(const Sketch& s, int guide, const std::set<int>& skip, Track& out, bool* whole = nullptr, std::vector<int>* ids = nullptr) {
    const SkConstraint* path = skPathOf(s, guide);
    const SkEntity* e = findEntity(s, path ? path->path[0] : guide);
    if (!e) return false;
    out = trackOfCurve(s, *e);
    if (out.empty()) return false;
    double size = 0;
    for (const Piece& q : out) size = std::max({size, std::abs(q.x0), std::abs(q.y0), std::abs(q.z0), std::abs(q.x1), std::abs(q.y1), std::abs(q.z1)});
    const double tol = 1e-7 * std::max(1.0, size);
    auto same = [&](double x, double y, double z, double u, double v, double w) { return std::hypot(x - u, y - v, z - w) < tol; };
    std::vector<int> others;
    if (path) others = path->path;
    else for (const SkEntity& k : s.entities) if (!skip.count(k.id) && !skIsDerivedItem(s, k.id)) others.push_back(k.id);
    std::set<int> used = {e->id};
    for (bool grew = true; grew;) {
        grew = false;
        const Piece first = out.front(), last = out.back();
        if (same(first.x0, first.y0, first.z0, last.x1, last.y1, last.z1)) break; // closed
        for (int id : others) {
            const SkEntity* k = used.count(id) ? nullptr : findEntity(s, id);
            if (!k) continue;
            Track more = trackOfCurve(s, *k);
            if (more.empty()) continue;
            auto turn = [&] { std::reverse(more.begin(), more.end()); for (Piece& p : more) p = p.reversed(); };
            const Piece a = more.front(), b = more.back();
            if (same(a.x0, a.y0, a.z0, last.x1, last.y1, last.z1)) out.insert(out.end(), more.begin(), more.end());
            else if (same(b.x1, b.y1, b.z1, last.x1, last.y1, last.z1)) { turn(); out.insert(out.end(), more.begin(), more.end()); }
            else if (same(b.x1, b.y1, b.z1, first.x0, first.y0, first.z0)) out.insert(out.begin(), more.begin(), more.end());
            else if (same(a.x0, a.y0, a.z0, first.x0, first.y0, first.z0)) { turn(); out.insert(out.begin(), more.begin(), more.end()); }
            else continue;
            used.insert(id);
            grew = true;
            break;
        }
    }
    if (ids) ids->assign(used.begin(), used.end());
    if (whole) {
        *whole = true;
        for (int id : others) if (path && !used.count(id)) *whole = false;
    }
    return true;
}
double trackLength(const Track& t) { double sum = 0; for (const Piece& p : t) sum += p.length(); return sum; }
void turnTrack(Track& t) { std::reverse(t.begin(), t.end()); for (Piece& q : t) q = q.reversed(); }
// The point at distance d along a track, and its direction there (its angle, in a flat sketch).
V3 alongTrack(const Track& t, double d, double* dirAngle = nullptr) {
    size_t k = 0;
    while (k + 1 < t.size() && d > t[k].length()) d -= t[k++].length();
    const Piece& p = t[k];
    const double len = p.length(), f = len > 0 ? std::clamp(d / len, 0.0, 1.0) : 0;
    if (p.arc) {
        const double a = p.t0 + (p.t1 - p.t0) * f, c = p.r * std::cos(a), s = p.r * std::sin(a);
        if (dirAngle) *dirAngle = a + (p.t1 > p.t0 ? kPi / 2 : -kPi / 2);
        return {p.cx + c * p.u[0] + s * p.v[0], p.cy + c * p.u[1] + s * p.v[1], p.cz + c * p.u[2] + s * p.v[2]};
    }
    if (dirAngle) *dirAngle = std::atan2(p.y1 - p.y0, p.x1 - p.x0);
    return {p.x0 + (p.x1 - p.x0) * f, p.y0 + (p.y1 - p.y0) * f, p.z0 + (p.z1 - p.z0) * f};
}
V3 wayOf(const Piece& p, double f) { // the unit direction f of the way along a piece
    if (p.arc) {
        const double a = p.t0 + (p.t1 - p.t0) * f, side = p.t1 > p.t0 ? 1 : -1, c = side * std::cos(a), s = -side * std::sin(a);
        return {s * p.u[0] + c * p.v[0], s * p.u[1] + c * p.v[1], s * p.u[2] + c * p.v[2]};
    }
    const V3 d = {p.x1 - p.x0, p.y1 - p.y0, p.z1 - p.z0};
    const double len = std::max(size3(d), 1e-300);
    return {d[0] / len, d[1] / len, d[2] / len};
}
// How a track has turned from distance d0 to d (d0 <= d): from one direction to the next the shortest way, so nothing
// twists about the track itself. In space only: a flat sketch's copies turn by the angle.
Xf turnAlong(const Track& t, double d0, double d) {
    Xf out;
    V3 now;
    bool have = false;
    auto go = [&](const V3& to) {
        if (have) {
            const V3 n = cross(now, to);
            const double s = size3(n), c = dot(now, to);
            if (s > 1e-12) out = after(turning({n[0] / s, n[1] / s, n[2] / s}, c, s), out);
            else if (c < 0) { // straight back: about any axis square to it
                const V3 off = cross(now, std::abs(now[2]) < 0.9 ? V3{0, 0, 1} : V3{1, 0, 0});
                const double len = size3(off);
                out = after(turning({off[0] / len, off[1] / len, off[2] / len}, -1, 0), out);
            }
        }
        now = to;
        have = true;
    };
    double from = 0;
    for (size_t k = 0; k < t.size(); ++k) {
        const double len = t[k].length(), to = from + len;
        const bool last = k + 1 == t.size() || d <= to;
        if (len > 0 && (d0 < to || last)) {
            const double f0 = std::clamp((d0 - from) / len, 0.0, 1.0), f1 = std::clamp((d - from) / len, 0.0, 1.0);
            go(wayOf(t[k], f0));
            const int steps = t[k].arc ? 1 + (int)(std::abs(t[k].t1 - t[k].t0) * (f1 - f0) / 1.5) : 1; // each under a half turn
            for (int i = 1; i <= steps; ++i) go(wayOf(t[k], f0 + (f1 - f0) * i / steps));
        }
        if (last) break;
        from = to;
    }
    return out;
}
// Whether p lies on a track, and how far along.
bool onTrack(const Track& t, const V3& p, double& d) {
    double best = 1e300, from = 0, size = 1;
    for (double c : p) size = std::max(size, std::abs(c));
    for (const Piece& q : t) {
        const double len = q.length();
        double f = 0;
        if (q.arc) {
            const V3 o = {p[0] - q.cx, p[1] - q.cy, p[2] - q.cz};
            const double sweep = q.t1 - q.t0;
            double a = std::atan2(dot(o, q.v), dot(o, q.u)) - q.t0; // how far round from its start, the way it runs
            if (sweep < 0) a = -a;
            a -= 2 * kPi * std::floor(a / (2 * kPi));
            const double all = std::abs(sweep);
            f = a <= all ? a / all : a - all < 2 * kPi - a ? 1 : 0;
        } else {
            const V3 way = {q.x1 - q.x0, q.y1 - q.y0, q.z1 - q.z0};
            f = std::clamp(dot({p[0] - q.x0, p[1] - q.y0, p[2] - q.z0}, way) / std::max(dot(way, way), 1e-300), 0.0, 1.0);
        }
        const double off = size3(plus(alongTrack({q}, f * len), p, -1));
        if (off <= (q.rough ? std::max(0.05 * len, 1e-6 * size) : 1e-6 * size) && off < best) { best = off; d = from + f * len; }
        from += len;
    }
    return best < 1e299;
}
// From one copy to the next, by how it was asked for: over: how much there is to spread evenly over, whole: the line's
// or path's length, which percents are of. Both below zero when there's none.
bool stepOf(int mode, double value, int n, double over, double whole, double& step, std::string& why) {
    switch (mode) {
    case kStepEven:
        if (over < 0) { why = "Pick a line to spread the copies along, or use a spacing."; return false; }
        step = n > 1 ? over / (n - 1) : 0;
        return true;
    case kStepPercent:
        if (whole < 0) { why = "Pick a line: a percentage is of its length."; return false; }
        step = whole * value / 100;
        return true;
    case kStepTotal: step = n > 1 ? value / (n - 1) : 0; return true;
    default: step = value; return true;
    }
}
// Inside a boundary made of any segments: an even number of crossings to the right is outside. Also how far from it.
struct Boundary {
    std::vector<std::array<double, 4>> segments;
    double lo[2] = {1e300, 1e300}, hi[2] = {-1e300, -1e300};
    bool inside(double x, double y) const {
        bool in = false;
        for (const auto& g : segments) {
            if ((g[1] > y) == (g[3] > y)) continue;
            if (x < g[0] + (y - g[1]) * (g[2] - g[0]) / (g[3] - g[1])) in = !in;
        }
        return in;
    }
    double distance(double x, double y) const {
        double best = 1e300;
        for (const auto& g : segments) {
            const double dx = g[2] - g[0], dy = g[3] - g[1], len2 = dx * dx + dy * dy;
            const double t = len2 > 0 ? std::clamp(((x - g[0]) * dx + (y - g[1]) * dy) / len2, 0.0, 1.0) : 0;
            best = std::min(best, std::hypot(x - g[0] - dx * t, y - g[1] - dy * t));
        }
        return best;
    }
};

// Grid or ring spots inside a boundary, kept `margin` from it, around (cx, cy) (itself left out). Rows run at `angle`
// degrees, `spacing` apart in a row, the next row shifted so a copy and its neighbor in it are `stagger` degrees apart.
// Rings: `spacing` apart, copies on each about `spacing` apart. Stops at `limit`, setting `capped`.
std::vector<std::pair<double, double>> fillSpots(const Boundary& b, double cx, double cy, double spacing, double stagger, double margin, double angle, int layout, int limit, bool& capped) {
    std::vector<std::pair<double, double>> out;
    capped = false;
    if (!(spacing > 0) || b.segments.empty()) return out;
    const double reach = std::hypot(std::max(std::abs(b.lo[0] - cx), std::abs(b.hi[0] - cx)), std::max(std::abs(b.lo[1] - cy), std::abs(b.hi[1] - cy)));
    auto take = [&](double x, double y) {
        if (std::hypot(x - cx, y - cy) < spacing * 1e-6) return true; // the sources' own spot
        // A spot on the boundary itself is neither in nor out by the even-odd test: it's left out, as any copy centered there would stick out.
        if (!b.inside(x, y) || b.distance(x, y) < std::max(margin, spacing * 1e-9)) return true;
        if ((int)out.size() >= limit) { capped = true; return false; }
        out.push_back({x, y});
        return true;
    };
    const double kPiHere = 3.14159265358979323846;
    if (layout == 1) {
        const int rings = (int)std::ceil(reach / spacing);
        for (int r = 1; r <= rings; ++r) {
            const double radius = r * spacing;
            const int n = std::max(1, (int)std::floor(2 * kPiHere * radius / spacing));
            for (int k = 0; k < n; ++k) {
                const double a = angle * kPiHere / 180 + 2 * kPiHere * k / n;
                if (!take(cx + radius * std::cos(a), cy + radius * std::sin(a))) return out;
            }
        }
        return out;
    }
    const double st = std::clamp(stagger, 1.0, 179.0) * kPiHere / 180;
    const double ux = std::cos(angle * kPiHere / 180), uy = std::sin(angle * kPiHere / 180);
    const double rowStep = spacing * std::sin(st), rowShift = spacing * std::cos(st);
    const int rows = (int)std::ceil(reach / rowStep) + 1;
    for (int j = -rows; j <= rows; ++j) {
        // Shifts add up row by row; folded back into one spacing so the grid stays put around the sources.
        double shift = std::fmod(j * rowShift, spacing);
        const int cols = (int)std::ceil(reach / spacing) + 2;
        for (int i = -cols; i <= cols; ++i) {
            const double along = i * spacing + shift, across = j * rowStep;
            if (!take(cx + along * ux - across * uy, cy + along * uy + across * ux)) return out;
        }
    }
    return out;
}

// The copies of a pattern that only moves its sources: one move per copy.
std::pair<int, int> gridOf(const SkPattern& p);
// A copy's key, from its place in the layout before any is skipped.
int keyOf(const SkPattern& p, int index) {
    if (p.kind != kSkLinear) return index + 1;
    const int n = gridOf(p).first;
    return (index + 1) / n * 1000 + (index + 1) % n;
}
// How many along each direction of a linear pattern, the sources included.
std::pair<int, int> gridOf(const SkPattern& p) {
    const int n = patternCount(p.count);
    return {n, p.two ? std::clamp(patternCount(p.count2), 1, std::max(1, kMaxCopies / n)) : 1};
}

bool movesOf(const Sketch& s, const SkPattern& p, const Picked& src, std::vector<Xf>& out, std::string& why, std::string& note) {
    const double sign = p.flip ? -1 : 1;
    const V3 mid = middleOf(s, src);
    const double mu = mid[0], mv = mid[1];
    switch (p.kind) {
    case kSkCircular: {
        const SkPoint* c = findPoint(s, p.dir);
        if (s.space) { // about a line, or about X, Y or Z through a point
            V3 at = {0, 0, 0}, axis = {0, 0, 0};
            if (c) { at = spot3(*c); axis[std::clamp(p.axis, 0, 2)] = 1; }
            else if (const SkEntity* l = findEntity(s, p.dir); l && l->type == SkType::Line && findPoint(s, l->p0) && findPoint(s, l->p1)) {
                at = spot3(*findPoint(s, l->p0));
                axis = plus(spot3(*findPoint(s, l->p1)), at, -1);
                const double len = size3(axis);
                if (len < 1e-12) { why = "The line it turns around has no length."; return false; }
                for (double& v : axis) v /= len;
            } else { why = "The point or line it turns around is gone. Pick another one."; return false; }
            const int n = patternCount(p.count);
            for (int k = 1; k < n; ++k) {
                const double a = k * sign * skPatternTurn(p) * kPi / 180;
                out.push_back(movedTo(turning(axis, std::cos(a), std::sin(a)), at, at));
            }
            return true;
        }
        if (!c) { why = "The center point is gone. Pick another one."; return false; }
        const int n = patternCount(p.count);
        const double step = skPatternTurn(p);
        for (int k = 1; k < n; ++k) out.push_back(turnedAbout(c->x, c->y, k * sign * step * kPi / 180));
        return true;
    }
    case kSkCurve: {
        Track line;
        bool whole = true;
        const std::set<int> skip(src.curves.begin(), src.curves.end());
        if (!trackAlong(s, p.dir, skip, line, &whole)) { why = "The curve it follows is gone. Pick another one."; return false; }
        if (!whole) { why = "The path it follows isn't continuous: its curves have to join end to end."; return false; }
        if (p.flip) turnTrack(line);
        const double length = trackLength(line);
        if (length < 1e-12) { why = "The curve it follows has no length."; return false; }
        const bool closed = std::hypot(line.front().x0 - line.back().x1, line.front().y0 - line.back().y1, line.front().z0 - line.back().z1) < 1e-7 * std::max(1.0, length);
        const int n = patternCount(p.count);
        // Sources already on the curve run on from where they are, so the copies stay on it; at its end, back along it.
        // Any others keep their distance from its start.
        double start = 0;
        const bool from = p.fromSource && onTrack(line, mid, start);
        if (from && !closed && length - start < 1e-7 * length) { turnTrack(line); start = length - start; }
        if (start < 1e-9 * length) start = 0;
        if (from && closed && start > 0) { // begun where the sources are, so distances run on past its seam
            Track head, tail;
            double d = start;
            for (const Piece& q : line) {
                const double len = q.length(), f = std::clamp(len > 0 ? d / len : 0, 0.0, 1.0);
                d = std::max(0.0, d - len);
                if (f >= 1) { head.push_back(q); continue; }
                if (f <= 0) { tail.push_back(q); continue; }
                Piece a = q, b = q;
                const V3 at = alongTrack({q}, f * len);
                a.x1 = b.x0 = at[0]; a.y1 = b.y0 = at[1]; a.z1 = b.z0 = at[2];
                a.t1 = b.t0 = q.t0 + (q.t1 - q.t0) * f;
                head.push_back(a); tail.push_back(b);
            }
            line = tail;
            line.insert(line.end(), head.begin(), head.end());
            start = 0;
        }
        const double room = length - start;
        double step = 0;
        if (p.equal) step = closed ? length / n : (n > 1 ? room / (n - 1) : 0);
        else if (!stepOf(p.step == kStepEven ? kStepSpacing : p.step, p.spacing, n, room, length, step, why)) return false;
        double a0 = 0;
        const V3 at0 = alongTrack(line, start, &a0);
        for (int k = 1; k < n; ++k) {
            const double d = k * step;
            if (d > room * (1 + 1e-9) || d < 0 || (from && closed && d > room * (1 - 1e-9))) { note = "Only " + std::to_string(k) + " fit along the curve at this spacing."; break; }
            double a = 0;
            const V3 at = alongTrack(line, std::min(start + d, length), &a);
            if (p.align && s.space) out.push_back(movedTo(turnAlong(line, start, std::min(start + d, length)), at0, at));
            else out.push_back(p.align ? turnedAbout(at0[0], at0[1], a - a0, at[0] - at0[0], at[1] - at0[1]) : shifted(at[0] - at0[0], at[1] - at0[1], at[2] - at0[2]));
        }
        return true;
    }
    case kSkPoints: {
        V3 by = mid;
        if (p.ref) { const SkPoint* r = findPoint(s, p.ref); if (!r) { why = "The point it goes by is gone."; return false; } by = spot3(*r); }
        for (int id : p.targets)
            if (const SkPoint* q = findPoint(s, id)) { const V3 d = plus(spot3(*q), by, -1); if (size3(d) > 1e-12) out.push_back(shifted(d[0], d[1], d[2])); }
        if (out.empty()) { why = "Click the points the copies go to."; return false; }
        return true;
    }
    case kSkFill: {
        if (s.space) { why = "Only a flat sketch has areas to fill."; return false; }
        Boundary b;
        for (int id : p.targets) {
            const SkEntity* e = findEntity(s, id);
            if (!e) continue;
            std::vector<std::pair<double, double>> line;
            skOutline(s, *e, line);
            for (size_t k = 1; k < line.size(); ++k) {
                b.segments.push_back({line[k - 1].first, line[k - 1].second, line[k].first, line[k].second});
                for (const auto& q : {line[k - 1], line[k]}) { b.lo[0] = std::min(b.lo[0], q.first); b.lo[1] = std::min(b.lo[1], q.second); b.hi[0] = std::max(b.hi[0], q.first); b.hi[1] = std::max(b.hi[1], q.second); }
            }
        }
        if (b.segments.empty()) { why = "Click the closed curves to fill."; return false; }
        if (!(p.spacing > 0)) { why = "The spacing has to be above zero."; return false; }
        bool capped = false;
        for (const auto& [x, y] : fillSpots(b, mu, mv, p.spacing, p.stagger, p.margin, p.angle, p.layout, kMaxCopies - 1, capped)) out.push_back(shifted(x - mu, y - mv));
        if (capped) note = "Stopped at " + std::to_string(kMaxCopies) + " copies: make the spacing larger.";
        return true;
    }
    case kSkTable:
        for (const std::vector<TableCell>& row : p.rows) {
            const double dx = row.size() > 0 ? row[0].value : 0, dy = row.size() > 1 ? row[1].value : 0, turn = row.size() > 2 ? row[2].value : 0;
            out.push_back(s.space ? shifted(dx, dy, turn) : turnedAbout(mu, mv, turn * kPi / 180, dx, dy)); // in space the third is Z
        }
        if (out.empty()) { why = "Add a row for each copy."; return false; }
        return true;
    default: { // linear
        double ux, uy, uz = 0, vx = 0, vy = 0, vz = 0;
        if (!skPatternStep(s, p, false, ux, uy, &why, &uz) || (p.two && !skPatternStep(s, p, true, vx, vy, &why, &vz))) return false;
        const auto [n, m] = gridOf(p);
        for (int j = 0; j < m; ++j)
            for (int k = j ? 0 : 1; k < n; ++k) out.push_back(shifted(k * ux + j * vx, k * uy + j * vy, k * uz + j * vz));
        if (p.two && m < patternCount(p.count2)) note = "Stopped at " + std::to_string(n * m) + " copies: make the counts smaller.";
        return true;
    }
    }
}

thread_local int t_variableDepth = 0; // a variable pattern solves copies of its sketch, which mustn't lay it out again

bool layoutOf(const Sketch& s, const SkPattern& p, const Picked& src, Layout& out, std::string& why) {
    const int P = (int)src.points.size(), C = (int)src.curves.size();
    if (p.kind == kSkVariable) {
        // Each copy is the sketch solved again with its row's dimensions, and takes where the sources went.
        if (t_variableDepth > 0) return false;
        if (p.rows.empty()) { why = "Add a row for each copy, and the dimensions it changes."; return false; }
        Sketch base = s;
        for (const SkPattern& other : base.patterns) eraseCopies(base, other.points, other.curves);
        base.patterns.clear();
        ++t_variableDepth;
        for (size_t row = 0; row < p.rows.size(); ++row) {
            Sketch k = base;
            for (size_t col = 0; col < p.columns.size() && col < p.rows[row].size(); ++col)
                for (SkConstraint& c : k.constraints) if (c.id == p.columns[col]) { c.value = p.rows[row][col].value; c.expr.clear(); c.driven = false; }
            const SolveResult solved = solveSketch(k);
            if (!solved.ok) { --t_variableDepth; why = "Copy " + std::to_string(row + 1) + " can't be solved with its values."; return false; }
            std::vector<V3> at;
            std::vector<double> radius;
            for (int j = 0; j < P; ++j) { const SkPoint* q = findPoint(k, src.points[j]); at.push_back(q ? spot3(*q) : V3{0, 0, 0}); }
            for (int j = 0; j < C; ++j) { const SkEntity* e = findEntity(k, src.curves[j]); radius.push_back(e ? e->r : 1); }
            out.at.push_back(at);
            out.keys.push_back((int)row + 1);
            out.radius.push_back(radius);
        }
        --t_variableDepth;
        return true;
    }
    std::vector<Xf> moves;
    if (!movesOf(s, p, src, moves, why, out.note)) return false;
    for (size_t k = 0; k < moves.size(); ++k) {
        const Xf& x = moves[k];
        const int key = keyOf(p, (int)k);
        if (std::find(p.skip.begin(), p.skip.end(), key) != p.skip.end()) continue;
        out.keys.push_back(key);
        std::vector<V3> at;
        std::vector<double> radius;
        for (int j = 0; j < P; ++j) at.push_back(x.of(spot3(*findPoint(s, src.points[j]))));
        for (int j = 0; j < C; ++j) radius.push_back(findEntity(s, src.curves[j])->r);
        out.at.push_back(at);
        out.radius.push_back(radius);
    }
    return true;
}

// Brings a pattern's copies in line with its sources and settings. Copies that are still the same shape keep their ids.
bool applyPattern(Sketch& s, SkPattern& p) {
    if (p.kind == kSkLinear && p.circular) p.kind = kSkCircular;
    p.circular = p.kind == kSkCircular;
    p.sources.erase(std::remove_if(p.sources.begin(), p.sources.end(), [&](int id) { return !findEntity(s, id) && !findPoint(s, id); }), p.sources.end());
    p.targets.erase(std::remove_if(p.targets.begin(), p.targets.end(), [&](int id) { return !findEntity(s, id) && !findPoint(s, id); }), p.targets.end());
    const Picked src = pickedOf(s, p.sources, p.kind == kSkCurve ? p.dir : 0); // anything derived drops out: it doesn't stay put for the solver
    const int P = (int)src.points.size(), C = (int)src.curves.size();
    bool changed = false;
    if (!P) {
        if (!p.points.empty() || !p.curves.empty()) { eraseCopies(s, p.points, p.curves); p.points.clear(); p.curves.clear(); changed = true; }
        p.problem = "There's nothing left to copy.";
        return changed;
    }
    Layout lay;
    std::string why;
    if (!layoutOf(s, p, src, lay, why)) { if (!why.empty()) p.problem = why; return false; }
    p.problem = lay.note;
    if (p.kind == kSkLinear) for (const bool second : {false, true}) { // an even spread's spacing is known, to show and to start from
        double u = 0, v = 0, w = 0;
        if ((second ? p.step2 : p.step) == kStepEven && (!second || p.two) && skPatternStep(s, p, second, u, v, nullptr, &w)) (second ? p.spacing2 : p.spacing) = size3({u, v, w});
    }
    const int want = (int)lay.at.size();
    // How many whole copies are there now, and do they still match the sources one for one?
    int have = (int)p.points.size() / P;
    bool same = (int)p.points.size() == have * P && (int)p.curves.size() == have * C;
    for (int k = 0; same && k < have; ++k) {
        std::map<int, int> to;
        for (int j = 0; j < P; ++j) to[src.points[j]] = p.points[k * P + j];
        for (int j = 0; same && j < P; ++j) same = findPoint(s, p.points[k * P + j]) != nullptr;
        for (int j = 0; same && j < C; ++j) {
            const SkEntity* a = findEntity(s, src.curves[j]); const SkEntity* b = findEntity(s, p.curves[k * C + j]);
            if (!b || b->type != a->type || b->ctrl.size() != a->ctrl.size()) { same = false; break; }
            const SkEntity want1 = copyCurve(*a, to, b->id);
            same = want1.p0 == b->p0 && want1.p1 == b->p1 && want1.p2 == b->p2 && want1.ctrl == b->ctrl;
        }
    }
    if (!same) { eraseCopies(s, p.points, p.curves); p.points.clear(); p.curves.clear(); have = 0; changed = true; }
    // Which old copy each new one is: the one with its key.
    std::vector<int> from(want, -1);
    std::vector<bool> used(have, false);
    const std::vector<int> oldKeys = (int)p.keys.size() == have ? p.keys : std::vector<int>{}; // a file's own copies are as they were laid
    std::map<int, int> oldAt;
    for (int k = 0; k < (int)oldKeys.size(); ++k) oldAt[oldKeys[k]] = k;
    for (int k = 0; k < want; ++k) {
        if (oldKeys.empty()) from[k] = k < have ? k : -1;
        else if (auto it = oldAt.find(lay.keys[k]); it != oldAt.end()) from[k] = it->second;
        if (from[k] >= 0) used[from[k]] = true;
    }
    p.keys = lay.keys;
    const std::vector<int> oldPoints = p.points, oldCurves = p.curves;
    for (int k = 0; k < have; ++k) if (!used[k]) {
        eraseCopies(s, std::vector<int>(oldPoints.begin() + k * P, oldPoints.begin() + (k + 1) * P), std::vector<int>(oldCurves.begin() + k * C, oldCurves.begin() + (k + 1) * C));
        changed = true;
    }
    p.points.clear(); p.curves.clear();
    for (int k = 0; k < want; ++k) {
        if (from[k] >= 0) {
            p.points.insert(p.points.end(), oldPoints.begin() + from[k] * P, oldPoints.begin() + (from[k] + 1) * P);
            p.curves.insert(p.curves.end(), oldCurves.begin() + from[k] * C, oldCurves.begin() + (from[k] + 1) * C);
            continue;
        }
        std::map<int, int> to;
        for (int j = 0; j < P; ++j) { const SkPoint* q = findPoint(s, src.points[j]); const int id = skAddPoint(s, q->x, q->y); to[src.points[j]] = id; p.points.push_back(id); }
        for (int j = 0; j < C; ++j) { const SkEntity copy = copyCurve(*findEntity(s, src.curves[j]), to, s.nextId++); s.entities.push_back(copy); p.curves.push_back(copy.id); }
        changed = true;
    }
    for (int k = 0; k < want; ++k) {
        for (int j = 0; j < P; ++j) {
            SkPoint* q = pointOf(s, p.points[k * P + j]);
            const auto [u, v, w] = lay.at[k][j];
            if (q->x != u || q->y != v || q->z != w) { q->x = u; q->y = v; q->z = w; changed = true; }
        }
        for (int j = 0; j < C; ++j) {
            const SkEntity* a = findEntity(s, src.curves[j]);
            const double r = lay.radius[k][j]; const bool construction = a->construction;
            SkEntity* b = entityOf(s, p.curves[k * C + j]);
            if (b->r != r || b->construction != construction) { b->r = r; b->construction = construction; changed = true; }
        }
    }
    return changed;
}
} // namespace

void skCarryCopies(Sketch& s, const Sketch& before) {
    for (SkPattern& p : s.patterns) for (const SkPattern& was : before.patterns) {
        if (p.id != was.id || p.points != was.points || p.curves != was.curves) continue;
        const Picked old = pickedOf(before, was.sources, was.kind == kSkCurve ? was.dir : 0), src = pickedOf(s, p.sources, p.kind == kSkCurve ? p.dir : 0);
        const size_t P = old.points.size(), C = old.curves.size();
        if (!P) continue;
        const size_t have = was.points.size() / P;
        if (was.points.size() != have * P || was.curves.size() != have * C) continue; // not in step: the next solve lays them out
        std::vector<int> points, curves, gonePoints, goneCurves;
        for (size_t k = 0; k < have; ++k) {
            std::map<int, int> to, curveTo; // this copy's own point or curve for each source's
            for (size_t j = 0; j < P; ++j) to[old.points[j]] = was.points[k * P + j];
            for (size_t j = 0; j < C; ++j) curveTo[old.curves[j]] = was.curves[k * C + j];
            for (int id : src.points) {
                if (!to.count(id)) { const SkPoint* q = findPoint(s, id); const double x = q->x, y = q->y; to[id] = skAddPoint(s, x, y); } // the layout below puts it in place, z too
                points.push_back(to[id]);
            }
            for (int id : src.curves) {
                const bool kept = curveTo.count(id) > 0;
                const SkEntity copy = copyCurve(*findEntity(s, id), to, kept ? curveTo[id] : s.nextId++);
                if (SkEntity* there = kept ? entityOf(s, copy.id) : nullptr) *there = copy; else s.entities.push_back(copy);
                curves.push_back(copy.id);
            }
        }
        for (int id : was.points) if (std::find(points.begin(), points.end(), id) == points.end()) gonePoints.push_back(id);
        for (int id : was.curves) if (std::find(curves.begin(), curves.end(), id) == curves.end()) goneCurves.push_back(id);
        p.points = points; p.curves = curves;
        eraseCopies(s, gonePoints, goneCurves);
    }
    skApplyPatterns(s); // laid out where they go
}
const SkConstraint* skPathOf(const Sketch& s, int id) {
    for (const SkConstraint& c : s.constraints) if (c.id == id && c.type == ConType::PathLength && !c.path.empty()) return &c;
    return nullptr;
}
double skFollowedLength(const Sketch& s, int guide, bool* whole) {
    Track t;
    if (whole) *whole = true;
    return trackAlong(s, guide, {}, t, whole) ? trackLength(t) : 0;
}
std::vector<int> skFollowedCurves(const Sketch& s, int guide, const std::vector<int>& skip) {
    Track t;
    std::vector<int> ids;
    trackAlong(s, guide, std::set<int>(skip.begin(), skip.end()), t, nullptr, &ids);
    return ids;
}
double skPatternTurn(const SkPattern& p) {
    const int n = patternCount(p.count);
    if (!p.equal) return p.angle;
    return std::abs(std::abs(p.angle) - 360) < 1e-9 ? p.angle / n : (n > 1 ? p.angle / (n - 1) : 0);
}
void skPatternSources(const Sketch& s, const SkPattern& p, std::vector<int>& points, std::vector<int>& curves) {
    const Picked src = pickedOf(s, p.sources, p.kind == kSkCurve ? p.dir : 0);
    points = src.points; curves = src.curves;
}
std::vector<SkPatternSpot> skPatternSpots(const Sketch& s, const SkPattern& p) {
    std::vector<SkPatternSpot> out;
    if (p.kind == kSkVariable) return out;
    const Picked src = pickedOf(s, p.sources, p.kind == kSkCurve ? p.dir : 0);
    std::vector<Xf> moves;
    std::string why, note;
    if (src.points.empty() || !movesOf(s, p, src, moves, why, note)) return out;
    const V3 mid = middleOf(s, src);
    for (size_t k = 0; k < moves.size(); ++k) {
        const V3 at = moves[k].of(mid);
        out.push_back({keyOf(p, (int)k), at[0], at[1], at[2]});
    }
    return out;
}
bool skPatternStep(const Sketch& s, const SkPattern& p, bool second, double& du, double& dv, std::string* why, double* dw) {
    const double angle = second ? p.angle2 : p.angle;
    const int mode = second ? p.step2 : p.step, n = second ? gridOf(p).second : gridOf(p).first;
    V3 way = {std::cos(angle * kPi / 180), std::sin(angle * kPi / 180), 0};
    if (s.space) { way = {0, 0, 0}; way[std::clamp(second ? p.axis2 : p.axis, 0, 2)] = 1; } // a 3D sketch's own X, Y or Z
    double sign = (second ? p.flip2 : p.flip) ? -1 : 1, over = -1, whole = -1;
    if (const SkEntity* l = findEntity(s, second ? p.dir2 : p.dir)) {
        const SkPoint* a = findPoint(s, l->p0); const SkPoint* b = findPoint(s, l->p1);
        const V3 along = a && b ? plus(spot3(*b), spot3(*a), -1) : V3{0, 0, 0};
        const double len = size3(along);
        if (l->type != SkType::Line || len < 1e-12) { if (why) *why = l->type != SkType::Line ? "The direction has to be a line." : "The direction line has no length."; return false; }
        for (int k = 0; k < 3; ++k) way[k] = along[k] / len;
        whole = len;
        if (mode == kStepEven) { // from the sources to the line's end they run to; already there, back to the other
            const double at = dot(plus(middleOf(s, pickedOf(s, p.sources, 0)), spot3(*a), -1), way), to = sign > 0 ? len - at : at;
            over = to;
            if (to < 1e-7 * len) { sign = -sign; over = len - to; }
        }
    }
    double step = 0;
    std::string text;
    if (!stepOf(mode, second ? p.spacing2 : p.spacing, n, over, whole, step, text)) { if (why) *why = text; return false; }
    step *= sign;
    du = step * way[0]; dv = step * way[1];
    if (dw) *dw = step * way[2];
    return true;
}

void skBakePatternStep(const Sketch& s, SkPattern& p, bool second) {
    int& step = second ? p.step2 : p.step;
    double u = 0, v = 0, w = 0;
    if (p.kind != kSkLinear || step == kStepSpacing) return;
    if (skPatternStep(s, p, second, u, v, nullptr, &w)) {
        const SkEntity* e = findEntity(s, second ? p.dir2 : p.dir);
        const SkPoint* a = e ? findPoint(s, e->p0) : nullptr; const SkPoint* b = e ? findPoint(s, e->p1) : nullptr;
        if (a && b) (second ? p.flip2 : p.flip) = dot({u, v, w}, plus(spot3(*b), spot3(*a), -1)) < 0; // an even spread may have turned back
        (second ? p.spacing2 : p.spacing) = size3({u, v, w});
    }
    step = kStepSpacing;
    (second ? p.spacing2Expr : p.spacingExpr).clear();
}

std::vector<std::pair<double, double>> fillPatternSpots(const std::vector<std::array<double, 4>>& segments, double cx, double cy, double spacing, double stagger, double margin,
                                                        double angle, int layout, int limit, bool& capped) {
    Boundary b;
    b.segments = segments;
    for (const auto& g : segments) {
        b.lo[0] = std::min({b.lo[0], g[0], g[2]}); b.lo[1] = std::min({b.lo[1], g[1], g[3]});
        b.hi[0] = std::max({b.hi[0], g[0], g[2]}); b.hi[1] = std::max({b.hi[1], g[1], g[3]});
    }
    return fillSpots(b, cx, cy, spacing, stagger, margin, angle, layout, limit, capped);
}

std::vector<int> skMirror(Sketch& s, const std::vector<int>& ids, int axis, std::string* why) {
    auto refuse = [&](const std::string& text) { if (why) *why = text; return std::vector<int>{}; };
    const SkEntity* line = findEntity(s, axis);
    if (!line || line->type != SkType::Line) return refuse("Mirror about a line, a construction line, or a plane or axis picked in the tree.");
    const SkPoint* o = findPoint(s, line->p0); const SkPoint* e = findPoint(s, line->p1);
    const double dx = e->x - o->x, dy = e->y - o->y, len2 = dx * dx + dy * dy;
    if (len2 < 1e-18) return refuse("The mirror line has no length.");
    const Picked picked = pickedOf(s, ids, axis);
    if (picked.points.empty())
        return refuse(picked.skippedEquation ? "Equation curves, spirals and helixes can't be mirrored yet." :
                      picked.skippedDerived ? "Text and pattern copies follow their own settings: mirror their sources instead." : "Select the curves to mirror first.");
    const double ox = o->x, oy = o->y;
    const int axisEnds[2] = {line->p0, line->p1};
    const double tol = 1e-6 * std::max(1.0, std::sqrt(len2));
    std::map<int, int> to;
    std::vector<int> out, lone;
    std::set<int> onCurves;
    for (int c : picked.curves) for (int p : skCurvePoints(*findEntity(s, c))) onCurves.insert(p);
    for (int id : picked.points) {
        const SkPoint* p = findPoint(s, id);
        const double t = ((p->x - ox) * dx + (p->y - oy) * dy) / len2, fx = ox + dx * t, fy = oy + dy * t;
        if (std::hypot(p->x - fx, p->y - fy) < tol) { // on the axis: its own mirror, kept there
            to[id] = id;
            bool held = id == axisEnds[0] || id == axisEnds[1] || skIsRef(s, id);
            for (const SkConstraint& c : s.constraints)
                if ((c.type == ConType::PointOnEntity || c.type == ConType::Midpoint) && c.a == id && c.b == axis) held = true;
            if (!held) skAddConstraint(s, ConType::PointOnEntity, id, axis);
            continue;
        }
        const int m = skAddPoint(s, 2 * fx - p->x, 2 * fy - p->y);
        to[id] = m;
        if (!onCurves.count(id)) { lone.push_back(m); skAddSymmetric(s, id, m, axis); } // a curve's points come with its pair
    }
    // Each curve and its image make one pair of the single Symmetric relation about this axis: it holds their points
    // (and a circle's or ellipse's size), so no Equal is needed.
    for (int id : picked.curves) {
        const SkEntity src = *findEntity(s, id);
        SkEntity k = copyCurve(src, to, s.nextId++);
        if (src.type == SkType::Arc) std::swap(k.p1, k.p2); // mirroring turns it the other way, and arcs run counter-clockwise
        s.entities.push_back(k);
        out.push_back(k.id);
        skAddSymmetric(s, id, k.id, axis);
    }
    out.insert(out.end(), lone.begin(), lone.end());
    if (why) why->clear();
    return out;
}

int skAddPattern(Sketch& s, const std::vector<int>& ids, bool circular, int dirOrCenter, double count, double spacingOrAngle, std::string* why) {
    SkPattern p;
    p.kind = circular ? kSkCircular : kSkLinear;
    p.dir = dirOrCenter;
    p.count = count;
    if (circular) p.angle = spacingOrAngle; else p.spacing = spacingOrAngle;
    return skAddPatternOf(s, ids, p, why);
}

int skAddPatternOf(Sketch& s, const std::vector<int>& ids, const SkPattern& settings, std::string* why) {
    auto refuse = [&](const std::string& text) { if (why) *why = text; return 0; };
    const bool circular = settings.kind == kSkCircular;
    const int dirOrCenter = settings.dir;
    // A source line can be its own direction; a curve pattern's path is never one of its sources.
    const Picked picked = pickedOf(s, ids, settings.kind == kSkCurve ? settings.dir : 0);
    if (picked.points.empty())
        return refuse(picked.skippedEquation ? "Equation curves, spirals and helixes can't be patterned yet." :
                      picked.skippedDerived ? "Text and pattern copies follow their own settings: pattern their sources instead." : "Select the curves to copy first.");
    const SkEntity* turnsAbout = s.space ? findEntity(s, dirOrCenter) : nullptr;
    if (circular && !findPoint(s, dirOrCenter) && !(turnsAbout && turnsAbout->type == SkType::Line))
        return refuse(s.space ? "A circular pattern turns around a line or a point: click one." : "A circular pattern turns around a point: click one.");
    if (settings.kind == kSkCurve && !findEntity(s, dirOrCenter) && !skPathOf(s, dirOrCenter)) return refuse("A curve driven pattern follows a curve: click one.");
    SkPattern p = settings;
    p.id = s.nextId++;
    p.circular = circular;
    p.points.clear(); p.curves.clear();
    p.sources = picked.curves;
    for (int id : picked.points) if (std::find(ids.begin(), ids.end(), id) != ids.end()) {
        bool onCurve = false;
        for (int c : picked.curves) { const std::vector<int> pts = skCurvePoints(*findEntity(s, c)); onCurve = onCurve || std::find(pts.begin(), pts.end(), id) != pts.end(); }
        if (!onCurve) p.sources.push_back(id);
    }
    applyPattern(s, p);
    if (!p.problem.empty() && p.curves.empty() && p.points.empty()) return refuse(p.problem);
    s.patterns.push_back(p);
    if (why) why->clear();
    return p.id;
}

const SkPattern* skPatternOf(const Sketch& s, int item) {
    for (const SkPattern& p : s.patterns)
        if (std::find(p.curves.begin(), p.curves.end(), item) != p.curves.end() || std::find(p.points.begin(), p.points.end(), item) != p.points.end()) return &p;
    return nullptr;
}
bool skIsDerivedItem(const Sketch& s, int item) { return skIsTextItem(s, item) || skPatternOf(s, item) != nullptr; }

bool skApplyPatterns(Sketch& s) {
    bool changed = false;
    for (size_t i = 0; i < s.patterns.size(); ++i) {
        SkPattern p = s.patterns[i]; // applying adds points and curves, which can't move the patterns
        if (applyPattern(s, p)) changed = true;
        s.patterns[i] = p;
    }
    const size_t before = s.patterns.size(); // one with nothing left to copy is gone
    s.patterns.erase(std::remove_if(s.patterns.begin(), s.patterns.end(), [](const SkPattern& p) { return p.sources.empty(); }), s.patterns.end());
    return changed || s.patterns.size() != before;
}

// Move, copy, rotate, scale and stretch, as SolidWorks' Move/Copy/Rotate/Scale/Stretch Entities. Points map by
// p' = c + d + R(angle) * S * (p - c). A relation or dimension is "inside" when everything it holds moves, "across" when
// it holds something that moves and something that doesn't (the sketch's frame counts as not moving, for Fix).
SkTransformResult skTransform(Sketch& s, const std::vector<int>& idsIn, const SkTransform& t, bool keepRelations, bool keepDimensions, bool copy, bool stretch) {
    SkTransformResult out;
    const bool turns = std::abs(t.angle) > 1e-9, scales = std::abs(t.sx - 1) > 1e-12 || std::abs(t.sy - 1) > 1e-12;
    std::vector<int> ids;
    for (int id : idsIn) {
        if (skIsRef(s, id) || skIsDerivedItem(s, id)) { ++out.skipped; continue; }
        const SkEntity* e = findEntity(s, id);
        if (e && e->type == SkType::Equation && (turns || scales)) { ++out.skipped; continue; } // its functions only shift
        if ((e || findPoint(s, id)) && std::find(ids.begin(), ids.end(), id) == ids.end()) ids.push_back(id);
    }
    if (copy) {
        const Sketch clip = skCopy(s, ids);
        ids = skPaste(s, clip, 0, 0);
        keepRelations = keepDimensions = true; // a copy holds only its own relations, which all move with it
    }
    std::set<int> curves, moved; // moved: the points that move
    for (int id : ids) {
        if (const SkEntity* e = findEntity(s, id)) { curves.insert(id); for (int p : skCurvePoints(*e)) moved.insert(p); }
        else moved.insert(id);
    }
    for (const SkRef& r : s.refs) if (r.point) moved.erase(r.point);
    // Not keeping relations: a point a moving curve shares with one that stays is split, so the two come apart.
    if (!keepRelations && !stretch) {
        std::map<int, int> to;
        for (const SkEntity& e : s.entities) {
            if (curves.count(e.id)) continue;
            for (int p : skCurvePoints(e)) if (moved.count(p) && !to.count(p)) {
                const SkPoint* q = findPoint(s, p);
                to[p] = skAddPoint(s, q->x, q->y);
            }
        }
        if (!to.empty()) {
            auto swap = [&](int& id) { auto it = to.find(id); if (it != to.end()) id = it->second; };
            for (SkEntity& e : s.entities) if (curves.count(e.id)) { swap(e.p0); swap(e.p1); if (e.type == SkType::Arc) swap(e.p2); for (int& c : e.ctrl) swap(c); }
            for (const auto& [from, copyId] : to) { moved.erase(from); moved.insert(copyId); }
            // A relation on the shared point whose other items all move goes with the moving copy.
            auto allMoved = [&](int id, int except) {
                if (!id || id == except) return true;
                if (const SkEntity* e = findEntity(s, id)) { for (int p : skCurvePoints(*e)) if (!moved.count(p)) return false; return true; }
                return moved.count(id) > 0;
            };
            for (SkConstraint& c : s.constraints)
                for (const auto& [from, copyId] : to)
                    if ((c.a == from || c.b == from) && !skIsFix(c.type) && allMoved(c.a, from) && allMoved(c.b, from) && allMoved(c.axis, from)) {
                        if (c.a == from) c.a = copyId;
                        if (c.b == from) c.b = copyId;
                    }
        }
    }
    // How much of an item moves: 0 none, 1 part, 2 all.
    auto share = [&](int id) {
        if (!id) return -1; // nothing there
        if (const SkEntity* e = findEntity(s, id)) {
            int n = 0, total = 0;
            for (int p : skCurvePoints(*e)) { ++total; n += moved.count(p) ? 1 : 0; }
            return n == 0 ? 0 : n == total ? 2 : 1;
        }
        return moved.count(id) ? 2 : 0;
    };
    auto isDimension = [](const SkConstraint& c) {
        switch (c.type) {
        case ConType::Distance: case ConType::HDistance: case ConType::VDistance: case ConType::Radius:
        case ConType::Angle: case ConType::PointLineDistance: case ConType::PathLength: return true;
        default: return false;
        }
    };
    // A turn by a quarter swaps horizontal and vertical; any other turn leaves them meaningless.
    const double quarters = t.angle / 90;
    const bool quarterTurn = turns && std::abs(quarters - std::round(quarters)) < 1e-9;
    const bool swapHV = quarterTurn && ((long long)std::llround(quarters) % 2 != 0);
    std::vector<int> drop, remeasure;
    for (SkConstraint& c : s.constraints) {
        if (c.driven) continue; // it only reads the size
        if (c.type == ConType::Symmetric) { // pair by pair: one moved with its image and the axis stays; else it breaks
            const bool axisMoves = share(c.axis) == 2;
            const size_t before = c.pairs.size();
            if (!keepRelations)
                c.pairs.erase(std::remove_if(c.pairs.begin(), c.pairs.end(), [&](const SkMirrorPair& m) {
                    const int ka = share(m.a), kb = share(m.b);
                    return (ka > 0 || kb > 0 || axisMoves) && !(ka == 2 && kb == 2 && axisMoves);
                }), c.pairs.end());
            if (c.pairs.size() != before) ++out.removedRelations;
            if (c.pairs.empty()) drop.push_back(c.id);
            continue;
        }
        std::vector<int> items = {c.a, c.b, c.axis};
        for (int p : c.path) items.push_back(p);
        if (c.type == ConType::OffsetEnd) items.push_back((int)c.value2);
        bool any = false, all = true;
        for (int id : items) { const int k = share(id); if (k < 0) continue; any = any || k > 0; all = all && k == 2; }
        if (!any) continue;
        if (skIsFix(c.type)) all = false; // held to the sketch's frame
        const bool dim = isDimension(c);
        if (!all) {
            if (dim ? !keepDimensions : !keepRelations) { drop.push_back(c.id); ++(dim ? out.removedDimensions : out.removedRelations); }
            continue;
        }
        const bool hv = c.type == ConType::Horizontal || c.type == ConType::Vertical || c.type == ConType::HDistance || c.type == ConType::VDistance;
        if (turns && hv) {
            if (swapHV) c.type = c.type == ConType::Horizontal ? ConType::Vertical : c.type == ConType::Vertical ? ConType::Horizontal
                                 : c.type == ConType::HDistance ? ConType::VDistance : ConType::HDistance;
            else if (!quarterTurn) { drop.push_back(c.id); ++(dim ? out.removedDimensions : out.removedRelations); continue; }
        }
        if (dim && scales) {
            if (c.expr.empty()) remeasure.push_back(c.id);
            else ++out.heldByExpression;
        }
    }
    for (int id : drop) skDeleteConstraint(s, id);
    // The points move.
    const double a = t.angle * kPi / 180, ca = std::cos(a), sa = std::sin(a);
    for (SkPoint& p : s.points) {
        if (!moved.count(p.id)) continue;
        const double x = (p.x - t.cx) * t.sx, y = (p.y - t.cy) * t.sy;
        p.x = t.cx + t.dx + x * ca - y * sa;
        p.y = t.cy + t.dy + x * sa + y * ca;
    }
    const double radiusScale = std::sqrt(std::abs(t.sx * t.sy));
    for (SkEntity& e : s.entities) {
        if (share(e.id) != 2) continue;
        if (skHasRadius(e.type)) e.r *= radiusScale;
        if (e.type == SkType::Arc && t.sx * t.sy < 0) std::swap(e.p1, e.p2); // mirrored, it runs the other way round
        if (e.type == SkType::Equation && !e.eqParams.count("at")) {
            auto shift = [](std::string& expr, double d) {
                if (std::abs(d) < 1e-12) return;
                char buf[64]; std::snprintf(buf, sizeof(buf), "%.10g", d);
                char* end = nullptr;
                const double v = std::strtod(expr.c_str(), &end);
                while (end && *end == ' ') ++end;
                if (expr.empty()) expr = buf;
                else if (end && *end == 0) { std::snprintf(buf, sizeof(buf), "%.10g", v + d); expr = buf; }
                else expr = "(" + expr + ") + " + buf;
            };
            shift(e.eqParams["ox"], t.dx); shift(e.eqParams["oy"], t.dy);
            for (size_t k = 0; k + 1 < e.eqSamples.size(); k += 2) { e.eqSamples[k] += t.dx; e.eqSamples[k + 1] += t.dy; }
        }
    }
    // Dimensions inside a scaled selection take their new sizes, so the solver keeps the new shape.
    if (!remeasure.empty()) {
        std::vector<bool> was;
        for (SkConstraint& c : s.constraints) { was.push_back(c.driven); if (std::find(remeasure.begin(), remeasure.end(), c.id) != remeasure.end()) c.driven = true; }
        skUpdateDriven(s);
        for (size_t i = 0; i < s.constraints.size(); ++i) s.constraints[i].driven = was[i];
    }
    out.items = ids;
    return out;
}

void skDeletePattern(Sketch& s, int id) {
    for (size_t i = 0; i < s.patterns.size(); ++i) {
        if (s.patterns[i].id != id) continue;
        const SkPattern p = s.patterns[i];
        s.patterns.erase(s.patterns.begin() + i);
        eraseCopies(s, p.points, p.curves);
        return;
    }
}
} // namespace anvil
