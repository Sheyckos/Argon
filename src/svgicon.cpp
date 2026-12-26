#include "svgicon.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <map>
#include <memory>
#include <unordered_map>

namespace {

const float kPi = 3.14159265f;
const int kSamples = 4; // per pixel along each side; everything is drawn hard-edged at this scale, then averaged down

// --- XML ---

struct Node {
    std::string tag;
    std::map<std::string, std::string> attrs;
    std::vector<std::unique_ptr<Node>> kids;
    const std::string* attr(const char* key) const {
        auto it = attrs.find(key);
        return it == attrs.end() ? nullptr : &it->second;
    }
    float num(const char* key, float fallback = 0) const {
        const std::string* a = attr(key);
        return a ? std::strtof(a->c_str(), nullptr) : fallback;
    }
};

std::string trimmed(const std::string& s) {
    size_t a = s.find_first_not_of(" \t\r\n"), b = s.find_last_not_of(" \t\r\n");
    return a == std::string::npos ? "" : s.substr(a, b - a + 1);
}

std::unique_ptr<Node> parseXml(const std::string& t) {
    auto root = std::make_unique<Node>();
    std::vector<Node*> open{root.get()};
    size_t i = 0;
    const size_t n = t.size();
    while ((i = t.find('<', i)) != std::string::npos && i + 1 < n) {
        if (t.compare(i, 4, "<!--") == 0) {
            i = t.find("-->", i);
            if (i == std::string::npos) break;
            i += 3;
            continue;
        }
        if (t[i + 1] == '?' || t[i + 1] == '!' || t[i + 1] == '/') {
            if (t[i + 1] == '/' && open.size() > 1) open.pop_back();
            i = t.find('>', i);
            if (i == std::string::npos) break;
            ++i;
            continue;
        }
        auto node = std::make_unique<Node>();
        size_t s = ++i;
        while (i < n && !std::isspace((unsigned char)t[i]) && t[i] != '/' && t[i] != '>') ++i;
        node->tag = t.substr(s, i - s);
        bool selfClosed = false;
        while (i < n) {
            while (i < n && std::isspace((unsigned char)t[i])) ++i;
            if (i >= n) break;
            if (t[i] == '>') { ++i; break; }
            if (t[i] == '/') { selfClosed = true; ++i; continue; }
            s = i;
            while (i < n && t[i] != '=' && t[i] != '>' && !std::isspace((unsigned char)t[i])) ++i;
            const std::string key = t.substr(s, i - s);
            while (i < n && t[i] != '"' && t[i] != '\'' && t[i] != '>') ++i;
            if (i >= n || t[i] == '>') continue;
            const char quote = t[i++];
            s = i;
            while (i < n && t[i] != quote) ++i;
            node->attrs[key] = t.substr(s, i - s);
            ++i;
        }
        // Style properties, like mix-blend-mode, are read as if they were attributes.
        if (const std::string* style = node->attr("style")) {
            const std::string text = *style;
            size_t at = 0;
            while (at < text.size()) {
                size_t end = text.find(';', at);
                if (end == std::string::npos) end = text.size();
                const size_t colon = text.find(':', at);
                if (colon != std::string::npos && colon < end) node->attrs[trimmed(text.substr(at, colon - at))] = trimmed(text.substr(colon + 1, end - colon - 1));
                at = end + 1;
            }
        }
        Node* raw = node.get();
        open.back()->kids.push_back(std::move(node));
        if (!selfClosed) open.push_back(raw);
    }
    return root;
}

// --- Geometry ---

struct Pt { float x = 0, y = 0; };
struct Sub { std::vector<Pt> pts; bool closed = false; };
using Shape = std::vector<Sub>;

struct Mat {
    float a = 1, b = 0, c = 0, d = 1, e = 0, f = 0;
    Pt apply(Pt p) const { return {a * p.x + c * p.y + e, b * p.x + d * p.y + f}; }
    Mat operator*(const Mat& o) const {
        return {a * o.a + c * o.b, b * o.a + d * o.b, a * o.c + c * o.d, b * o.c + d * o.d, a * o.e + c * o.f + e, b * o.e + d * o.f + f};
    }
    Mat inverse() const {
        const float det = a * d - b * c;
        if (std::fabs(det) < 1e-12f) return {};
        return {d / det, -b / det, -c / det, a / det, (c * f - d * e) / det, (b * e - a * f) / det};
    }
    float scale() const { return std::sqrt(std::fabs(a * d - b * c)); }
};

std::vector<float> numberList(const char* p) {
    std::vector<float> out;
    while (*p) {
        while (*p == ' ' || *p == ',' || *p == '\t' || *p == '\n' || *p == '\r') ++p;
        if (!*p) break;
        char* end = nullptr;
        const float v = std::strtof(p, &end);
        if (end == p) break;
        out.push_back(v);
        p = end;
    }
    return out;
}

Mat parseTransform(const std::string& text) {
    Mat m;
    size_t at = 0;
    while (true) {
        const size_t open = text.find('(', at);
        if (open == std::string::npos) break;
        const size_t close = text.find(')', open);
        if (close == std::string::npos) break;
        const std::string name = trimmed(text.substr(at, open - at));
        const std::vector<float> v = numberList(text.substr(open + 1, close - open - 1).c_str());
        Mat t;
        if (name == "translate" && !v.empty()) { t.e = v[0]; t.f = v.size() > 1 ? v[1] : 0; }
        else if (name == "scale" && !v.empty()) { t.a = v[0]; t.d = v.size() > 1 ? v[1] : v[0]; }
        else if (name == "matrix" && v.size() >= 6) t = {v[0], v[1], v[2], v[3], v[4], v[5]};
        else if (name == "rotate" && !v.empty()) {
            const float r = v[0] * kPi / 180, cs = std::cos(r), sn = std::sin(r);
            t = {cs, sn, -sn, cs, 0, 0};
            if (v.size() >= 3) t = Mat{1, 0, 0, 1, v[1], v[2]} * t * Mat{1, 0, 0, 1, -v[1], -v[2]};
        }
        m = m * t;
        at = close + 1;
    }
    return m;
}

void addArc(std::vector<Pt>& out, Pt from, float rx, float ry, float degrees, bool large, bool sweep, Pt to, int steps) {
    rx = std::fabs(rx); ry = std::fabs(ry);
    if (rx < 1e-6f || ry < 1e-6f) { out.push_back(to); return; }
    // The endpoint-to-center conversion from the SVG specification.
    const float phi = degrees * kPi / 180, cs = std::cos(phi), sn = std::sin(phi);
    const float dx = (from.x - to.x) / 2, dy = (from.y - to.y) / 2;
    const float x1 = cs * dx + sn * dy, y1 = -sn * dx + cs * dy;
    const float grow = x1 * x1 / (rx * rx) + y1 * y1 / (ry * ry);
    if (grow > 1) { rx *= std::sqrt(grow); ry *= std::sqrt(grow); }
    const float top = rx * rx * ry * ry - rx * rx * y1 * y1 - ry * ry * x1 * x1;
    const float bottom = rx * rx * y1 * y1 + ry * ry * x1 * x1;
    float k = bottom > 0 ? std::sqrt(std::max(0.0f, top / bottom)) : 0;
    if (large == sweep) k = -k;
    const float cx1 = k * rx * y1 / ry, cy1 = -k * ry * x1 / rx;
    const float cx = cs * cx1 - sn * cy1 + (from.x + to.x) / 2, cy = sn * cx1 + cs * cy1 + (from.y + to.y) / 2;
    const float start = std::atan2((y1 - cy1) / ry, (x1 - cx1) / rx);
    float delta = std::atan2((-y1 - cy1) / ry, (-x1 - cx1) / rx) - start;
    if (sweep && delta < 0) delta += 2 * kPi;
    if (!sweep && delta > 0) delta -= 2 * kPi;
    const int count = std::max(4, int(steps * std::fabs(delta) / kPi));
    for (int i = 1; i < count; ++i) {
        const float angle = start + delta * i / count, ux = rx * std::cos(angle), uy = ry * std::sin(angle);
        out.push_back({cs * ux - sn * uy + cx, sn * ux + cs * uy + cy});
    }
    out.push_back(to);
}

Shape parsePath(const std::string& d, int steps) {
    Shape shape;
    const char* p = d.c_str();
    char cmd = 0;
    Pt cur, start, lastControl;
    bool lastWasCubic = false;
    auto skip = [&]() { while (*p == ' ' || *p == ',' || *p == '\t' || *p == '\n' || *p == '\r') ++p; };
    auto number = [&](float& v) {
        skip();
        char* end = nullptr;
        v = std::strtof(p, &end);
        if (end == p) return false;
        p = end;
        return true;
    };
    auto flag = [&](bool& v) { // arc flags may be written with nothing between them
        skip();
        if (*p != '0' && *p != '1') return false;
        v = *p++ == '1';
        return true;
    };
    auto drawing = [&]() -> std::vector<Pt>& {
        if (shape.empty() || shape.back().closed) { shape.emplace_back(); shape.back().pts.push_back(cur); }
        return shape.back().pts;
    };
    auto cubic = [&](Pt c1, Pt c2, Pt end) {
        std::vector<Pt>& out = drawing();
        for (int i = 1; i <= steps; ++i) {
            const float t = float(i) / steps, u = 1 - t, a = u * u * u, b = 3 * u * u * t, c = 3 * u * t * t, e = t * t * t;
            out.push_back({a * cur.x + b * c1.x + c * c2.x + e * end.x, a * cur.y + b * c1.y + c * c2.y + e * end.y});
        }
        lastControl = c2;
        lastWasCubic = true;
        cur = end;
    };
    while (true) {
        skip();
        if (!*p) break;
        if (std::isalpha((unsigned char)*p)) cmd = *p++;
        else if (!cmd) break;
        const bool rel = std::islower((unsigned char)cmd) != 0;
        const char c = (char)std::toupper((unsigned char)cmd);
        const Pt o = rel ? cur : Pt{};
        const bool wasCubic = lastWasCubic;
        lastWasCubic = false;
        float v[6];
        bool large = false, sweep = false;
        if (c == 'Z') {
            if (!shape.empty()) shape.back().closed = true;
            cur = start;
            cmd = 0;
        } else if (c == 'M') {
            if (!number(v[0]) || !number(v[1])) break;
            cur = start = {o.x + v[0], o.y + v[1]};
            shape.emplace_back();
            shape.back().pts.push_back(cur);
            cmd = rel ? 'l' : 'L'; // further pairs are lines
        } else if (c == 'L') {
            if (!number(v[0]) || !number(v[1])) break;
            cur = {o.x + v[0], o.y + v[1]};
            drawing().push_back(cur);
        } else if (c == 'H') {
            if (!number(v[0])) break;
            cur.x = o.x + v[0];
            drawing().push_back(cur);
        } else if (c == 'V') {
            if (!number(v[0])) break;
            cur.y = o.y + v[0];
            drawing().push_back(cur);
        } else if (c == 'C') {
            bool ok = true;
            for (float& x : v) ok = ok && number(x);
            if (!ok) break;
            cubic({o.x + v[0], o.y + v[1]}, {o.x + v[2], o.y + v[3]}, {o.x + v[4], o.y + v[5]});
        } else if (c == 'S') {
            bool ok = true;
            for (int i = 0; i < 4; ++i) ok = ok && number(v[i]);
            if (!ok) break;
            const Pt c1 = wasCubic ? Pt{2 * cur.x - lastControl.x, 2 * cur.y - lastControl.y} : cur;
            cubic(c1, {o.x + v[0], o.y + v[1]}, {o.x + v[2], o.y + v[3]});
        } else if (c == 'Q') { // a quadratic, raised to the cubic it equals
            if (!number(v[0]) || !number(v[1]) || !number(v[2]) || !number(v[3])) break;
            const Pt q{o.x + v[0], o.y + v[1]}, end{o.x + v[2], o.y + v[3]};
            cubic({cur.x + 2.0f / 3 * (q.x - cur.x), cur.y + 2.0f / 3 * (q.y - cur.y)}, {end.x + 2.0f / 3 * (q.x - end.x), end.y + 2.0f / 3 * (q.y - end.y)}, end);
            lastWasCubic = false;
        } else if (c == 'A') {
            if (!number(v[0]) || !number(v[1]) || !number(v[2]) || !flag(large) || !flag(sweep) || !number(v[3]) || !number(v[4])) break;
            const Pt end{o.x + v[3], o.y + v[4]};
            addArc(drawing(), cur, v[0], v[1], v[2], large, sweep, end, steps);
            cur = end;
        } else {
            break;
        }
    }
    return shape;
}

Shape ellipseShape(float cx, float cy, float rx, float ry, int steps) {
    Sub sub;
    sub.closed = true;
    const int count = steps * 2;
    for (int i = 0; i < count; ++i) {
        const float angle = 2 * kPi * i / count;
        sub.pts.push_back({cx + rx * std::cos(angle), cy + ry * std::sin(angle)});
    }
    return {sub};
}

Shape rectShape(const Node& n, int steps) {
    const float x = n.num("x"), y = n.num("y"), w = n.num("width"), h = n.num("height");
    float rx = n.num("rx", -1), ry = n.num("ry", -1);
    if (rx < 0) rx = ry;
    if (ry < 0) ry = rx;
    rx = std::min(std::max(rx, 0.0f), w / 2);
    ry = std::min(std::max(ry, 0.0f), h / 2);
    Sub sub;
    sub.closed = true;
    if (rx <= 0 || ry <= 0) {
        sub.pts = {{x, y}, {x + w, y}, {x + w, y + h}, {x, y + h}};
        return {sub};
    }
    const Pt centers[4] = {{x + w - rx, y + ry}, {x + w - rx, y + h - ry}, {x + rx, y + h - ry}, {x + rx, y + ry}};
    for (int corner = 0; corner < 4; ++corner)
        for (int i = 0; i <= steps / 2; ++i) {
            const float angle = kPi / 2 * (corner - 1) + kPi / 2 * i / (steps / 2);
            sub.pts.push_back({centers[corner].x + rx * std::cos(angle), centers[corner].y + ry * std::sin(angle)});
        }
    return {sub};
}

// Marks the samples inside the polygons, which are already in sample coordinates. Samples sit at pixel centers.
void scanFill(const std::vector<std::vector<Pt>>& polys, bool evenOdd, std::vector<unsigned char>& cov, int n) {
    float low = 1e30f, high = -1e30f;
    for (const auto& poly : polys)
        for (const Pt& p : poly) { low = std::min(low, p.y); high = std::max(high, p.y); }
    if (low > high) return;
    const int first = std::max(0, int(std::floor(low))), last = std::min(n - 1, int(std::ceil(high)));
    std::vector<std::pair<float, int>> hits;
    for (int y = first; y <= last; ++y) {
        const float yc = y + 0.5f;
        hits.clear();
        for (const auto& poly : polys) {
            const size_t count = poly.size();
            for (size_t i = 0; i < count; ++i) {
                const Pt& a = poly[i];
                const Pt& b = poly[(i + 1) % count];
                if ((a.y <= yc) == (b.y <= yc)) continue;
                hits.push_back({a.x + (yc - a.y) / (b.y - a.y) * (b.x - a.x), b.y > a.y ? 1 : -1});
            }
        }
        std::sort(hits.begin(), hits.end(), [](const auto& l, const auto& r) { return l.first < r.first; });
        int winding = 0;
        for (size_t i = 0; i + 1 < hits.size(); ++i) {
            winding += hits[i].second;
            if (evenOdd ? (i % 2 != 0) : winding == 0) continue;
            const int from = std::max(0, int(std::ceil(hits[i].first - 0.5f))), to = std::min(n, int(std::ceil(hits[i + 1].first - 0.5f)));
            for (int x = from; x < to; ++x) cov[size_t(y) * n + x] = 1;
        }
    }
}

struct Style {
    std::string fill = "black", stroke = "none", cap = "butt", join = "miter", fillRule = "nonzero";
    float fillOpacity = 1, strokeOpacity = 1, width = 1, miter = 4, dashOffset = 0;
    std::vector<float> dash;
};

Shape dashed(const Shape& shape, const std::vector<float>& pattern, float offset) {
    float total = 0;
    for (float v : pattern) total += v;
    if (total <= 0) return shape;
    Shape out;
    for (const Sub& sub : shape) {
        std::vector<Pt> pts = sub.pts;
        if (sub.closed && !pts.empty()) pts.push_back(pts.front());
        size_t index = 0;
        float left = std::fmod(offset, total);
        while (left >= pattern[index]) { left -= pattern[index]; index = (index + 1) % pattern.size(); }
        left = pattern[index] - left;
        bool on = index % 2 == 0;
        if (on && !pts.empty()) { out.emplace_back(); out.back().pts.push_back(pts[0]); }
        for (size_t i = 0; i + 1 < pts.size(); ++i) {
            Pt a = pts[i];
            const Pt b = pts[i + 1];
            float len = std::hypot(b.x - a.x, b.y - a.y);
            while (len > left) {
                const float t = left / len;
                a = {a.x + (b.x - a.x) * t, a.y + (b.y - a.y) * t};
                len -= left;
                if (on) out.back().pts.push_back(a);
                index = (index + 1) % pattern.size();
                left = pattern[index];
                on = index % 2 == 0;
                if (on) { out.emplace_back(); out.back().pts.push_back(a); }
                if (left <= 0) left = 1e-4f;
            }
            left -= len;
            if (on) out.back().pts.push_back(b);
        }
    }
    return out;
}

// A stroke is laid down as one convex piece per segment, join and cap. Marking samples makes the overlaps harmless.
void strokeShape(const Shape& input, const Style& st, const Mat& m, std::vector<unsigned char>& cov, int n) {
    const float half = st.width / 2;
    if (half <= 0) return;
    const Shape shape = st.dash.empty() ? input : dashed(input, st.dash, st.dashOffset);
    auto piece = [&](std::vector<Pt> poly) {
        for (Pt& p : poly) p = m.apply(p);
        scanFill({poly}, false, cov, n);
    };
    auto disc = [&](Pt c) {
        std::vector<Pt> poly;
        for (int i = 0; i < 20; ++i) poly.push_back({c.x + half * std::cos(2 * kPi * i / 20), c.y + half * std::sin(2 * kPi * i / 20)});
        piece(poly);
    };
    for (const Sub& sub : shape) {
        std::vector<Pt> pts;
        for (const Pt& p : sub.pts)
            if (pts.empty() || std::hypot(p.x - pts.back().x, p.y - pts.back().y) > 1e-5f) pts.push_back(p);
        if (sub.closed && pts.size() > 1 && std::hypot(pts.front().x - pts.back().x, pts.front().y - pts.back().y) <= 1e-5f) pts.pop_back();
        if (pts.size() < 2) {
            if (!pts.empty() && st.cap == "round") disc(pts[0]);
            continue;
        }
        const size_t count = sub.closed ? pts.size() : pts.size() - 1;
        std::vector<Pt> dirs(count);
        for (size_t i = 0; i < count; ++i) {
            const Pt a = pts[i], b = pts[(i + 1) % pts.size()];
            const float len = std::hypot(b.x - a.x, b.y - a.y);
            const Pt d{(b.x - a.x) / len, (b.y - a.y) / len};
            dirs[i] = d;
            const Pt w{-d.y * half, d.x * half};
            piece({{a.x + w.x, a.y + w.y}, {b.x + w.x, b.y + w.y}, {b.x - w.x, b.y - w.y}, {a.x - w.x, a.y - w.y}});
        }
        for (size_t i = sub.closed ? 0 : 1; i < count; ++i) {
            const Pt v = pts[i], d0 = dirs[(i + count - 1) % count], d1 = dirs[i];
            const float cross = d0.x * d1.y - d0.y * d1.x, dot = d0.x * d1.x + d0.y * d1.y;
            if (std::fabs(cross) < 1e-5f && dot > 0) continue;
            const float side = cross > 0 ? -1.0f : 1.0f;
            const Pt n0{-d0.y * side, d0.x * side}, n1{-d1.y * side, d1.x * side};
            const Pt o0{v.x + n0.x * half, v.y + n0.y * half}, o1{v.x + n1.x * half, v.y + n1.y * half};
            if (dot > 0.98f) { piece({v, o0, o1}); continue; } // along a flattened curve
            if (st.join == "round") { disc(v); continue; }
            const float ratio = 1 / std::max(1e-4f, std::sqrt((1 + dot) / 2));
            if (st.join == "miter" && ratio <= st.miter) {
                const Pt sum{n0.x + n1.x, n0.y + n1.y};
                const float len = std::max(1e-5f, std::hypot(sum.x, sum.y));
                piece({v, o0, {v.x + sum.x / len * half * ratio, v.y + sum.y / len * half * ratio}, o1});
            } else {
                piece({v, o0, o1});
            }
        }
        if (!sub.closed) {
            const Pt starts[2] = {pts.front(), pts.back()};
            const Pt out[2] = {{-dirs.front().x, -dirs.front().y}, dirs.back()};
            for (int e = 0; e < 2; ++e) {
                if (st.cap == "round") disc(starts[e]);
                else if (st.cap == "square") {
                    const Pt c = starts[e], d = out[e], w{-d.y * half, d.x * half}, f{d.x * half, d.y * half};
                    piece({{c.x + w.x, c.y + w.y}, {c.x + w.x + f.x, c.y + w.y + f.y}, {c.x - w.x + f.x, c.y - w.y + f.y}, {c.x - w.x, c.y - w.y}});
                }
            }
        }
    }
}

// --- Color ---

struct Rgb { float r = 0, g = 0, b = 0; };

Rgb parseColor(const std::string& text) {
    const std::string s = trimmed(text);
    if (s == "white") return {1, 1, 1};
    if (s.size() == 7 && s[0] == '#') {
        const long v = std::strtol(s.c_str() + 1, nullptr, 16);
        return {((v >> 16) & 255) / 255.0f, ((v >> 8) & 255) / 255.0f, (v & 255) / 255.0f};
    }
    if (s.size() == 4 && s[0] == '#') {
        const long v = std::strtol(s.c_str() + 1, nullptr, 16);
        return {((v >> 8) & 15) / 15.0f, ((v >> 4) & 15) / 15.0f, (v & 15) / 15.0f};
    }
    return {};
}

struct Layer {
    int n = 0;
    std::vector<float> px; // premultiplied RGBA
    explicit Layer(int size) : n(size), px(size_t(size) * size * 4, 0.0f) {}
    float* at(int x, int y) { return &px[(size_t(y) * n + x) * 4]; }
};

// Puts src over or into dst, following the compositing specification on premultiplied values.
void composite(Layer& dst, const Layer& src, const std::string& mode) {
    const size_t count = dst.px.size();
    for (size_t i = 0; i < count; i += 4) {
        const float* s = &src.px[i];
        float* d = &dst.px[i];
        const float sa = s[3], da = d[3];
        if (mode == "plus-lighter") {
            for (int c = 0; c < 4; ++c) d[c] = std::min(1.0f, d[c] + s[c]);
        } else if (mode == "difference") {
            for (int c = 0; c < 3; ++c) d[c] = s[c] + d[c] - 2 * std::min(s[c] * da, d[c] * sa);
            d[3] = sa + da - sa * da;
        } else {
            for (int c = 0; c < 4; ++c) d[c] = s[c] + d[c] * (1 - sa);
        }
    }
}

struct Stop { float at; Rgb color; float alpha; };

struct Paint {
    bool none = true;
    Rgb color;
    float opacity = 1;
    bool gradient = false, radial = false;
    std::vector<Stop> stops;
    Mat toGradient;
    float x1 = 0, y1 = 0, x2 = 0, y2 = 0, r = 1;

    void sample(float x, float y, float out[4]) const {
        if (!gradient) {
            out[0] = color.r * opacity; out[1] = color.g * opacity; out[2] = color.b * opacity; out[3] = opacity;
            return;
        }
        const Pt p = toGradient.apply({x, y});
        float t;
        if (radial) t = std::hypot(p.x - x1, p.y - y1) / std::max(r, 1e-6f);
        else {
            const float dx = x2 - x1, dy = y2 - y1;
            t = ((p.x - x1) * dx + (p.y - y1) * dy) / std::max(dx * dx + dy * dy, 1e-9f);
        }
        Rgb c = stops.back().color;
        float a = stops.back().alpha;
        if (t <= stops.front().at) { c = stops.front().color; a = stops.front().alpha; }
        else for (size_t i = 0; i + 1 < stops.size(); ++i)
            if (t <= stops[i + 1].at) {
                const Stop& s0 = stops[i];
                const Stop& s1 = stops[i + 1];
                const float k = s1.at > s0.at ? (t - s0.at) / (s1.at - s0.at) : 1;
                c = {s0.color.r + (s1.color.r - s0.color.r) * k, s0.color.g + (s1.color.g - s0.color.g) * k, s0.color.b + (s1.color.b - s0.color.b) * k};
                a = s0.alpha + (s1.alpha - s0.alpha) * k;
                break;
            }
        a *= opacity;
        out[0] = c.r * a; out[1] = c.g * a; out[2] = c.b * a; out[3] = a;
    }
};

// --- The document ---

struct Doc {
    std::map<std::string, const Node*> ids;
    int n = 0, steps = 16, depth = 0;

    void index(const Node& node) {
        if (const std::string* id = node.attr("id")) ids[*id] = &node;
        for (const auto& kid : node.kids) index(*kid);
    }

    // The target of url(#id), or of a use element's href.
    const Node* reference(const std::string* text) const {
        if (!text) return nullptr;
        const size_t hash = text->find('#');
        if (hash == std::string::npos) return nullptr;
        size_t end = text->find_first_of(")'\"", hash);
        if (end == std::string::npos) end = text->size();
        auto it = ids.find(text->substr(hash + 1, end - hash - 1));
        return it == ids.end() ? nullptr : it->second;
    }

    Paint makePaint(const std::string& value, float opacity, const Mat& m) const {
        Paint p;
        p.opacity = opacity;
        if (value == "none" || value.empty()) return p;
        if (value.rfind("url(", 0) != 0) { p.none = false; p.color = parseColor(value); return p; }
        const Node* g = reference(&value);
        if (!g) return p;
        for (const auto& kid : g->kids) {
            if (kid->tag != "stop") continue;
            const std::string* color = kid->attr("stop-color");
            p.stops.push_back({kid->num("offset"), color ? parseColor(*color) : Rgb{}, kid->num("stop-opacity", 1)});
        }
        if (p.stops.empty()) return p;
        p.none = false;
        p.gradient = true;
        p.radial = g->tag == "radialGradient";
        if (p.radial) { p.x1 = g->num("cx"); p.y1 = g->num("cy"); p.r = g->num("r"); }
        else { p.x1 = g->num("x1"); p.y1 = g->num("y1"); p.x2 = g->num("x2"); p.y2 = g->num("y2"); }
        const std::string* transform = g->attr("gradientTransform");
        p.toGradient = (m * (transform ? parseTransform(*transform) : Mat{})).inverse();
        return p;
    }

    static void paintInto(Layer& out, const std::vector<unsigned char>& cov, const Paint& paint) {
        float c[4];
        for (int y = 0; y < out.n; ++y)
            for (int x = 0; x < out.n; ++x) {
                if (!cov[size_t(y) * out.n + x]) continue;
                paint.sample(x + 0.5f, y + 0.5f, c);
                float* d = out.at(x, y);
                for (int i = 0; i < 4; ++i) d[i] = c[i] + d[i] * (1 - c[3]);
            }
    }

    static void inherit(const Node& node, Style& st) {
        if (auto* a = node.attr("fill")) st.fill = trimmed(*a);
        if (auto* a = node.attr("stroke")) st.stroke = trimmed(*a);
        if (auto* a = node.attr("stroke-linecap")) st.cap = *a;
        if (auto* a = node.attr("stroke-linejoin")) st.join = *a;
        if (auto* a = node.attr("fill-rule")) st.fillRule = *a;
        st.fillOpacity = node.num("fill-opacity", st.fillOpacity);
        st.strokeOpacity = node.num("stroke-opacity", st.strokeOpacity);
        st.width = node.num("stroke-width", st.width);
        st.miter = node.num("stroke-miterlimit", st.miter);
        st.dashOffset = node.num("stroke-dashoffset", st.dashOffset);
        if (auto* a = node.attr("stroke-dasharray")) {
            st.dash = *a == "none" ? std::vector<float>{} : numberList(a->c_str());
            if (st.dash.size() % 2) st.dash.insert(st.dash.end(), st.dash.begin(), st.dash.end());
        }
    }

    void drawShape(const Shape& shape, const Style& st, const Mat& m, Layer& out) const {
        const Paint fill = makePaint(st.fill, st.fillOpacity, m);
        if (!fill.none) {
            std::vector<std::vector<Pt>> polys;
            for (const Sub& sub : shape) {
                std::vector<Pt> poly = sub.pts;
                for (Pt& p : poly) p = m.apply(p);
                polys.push_back(std::move(poly));
            }
            std::vector<unsigned char> cov(size_t(n) * n, 0);
            scanFill(polys, st.fillRule == "evenodd", cov, n);
            paintInto(out, cov, fill);
        }
        const Paint stroke = makePaint(st.stroke, st.strokeOpacity, m);
        if (!stroke.none) {
            std::vector<unsigned char> cov(size_t(n) * n, 0);
            strokeShape(shape, st, m, cov, n);
            paintInto(out, cov, stroke);
        }
    }

    void clearOutside(Layer& layer, const Node& region, const Mat& m) const {
        if (!region.attr("x") || !region.attr("width")) return;
        const float x0 = region.num("x"), y0 = region.num("y"), x1 = x0 + region.num("width"), y1 = y0 + region.num("height");
        const Mat inv = m.inverse();
        for (int y = 0; y < n; ++y)
            for (int x = 0; x < n; ++x) {
                const Pt p = inv.apply({x + 0.5f, y + 0.5f});
                if (p.x < x0 || p.x > x1 || p.y < y0 || p.y > y1) { float* d = layer.at(x, y); d[0] = d[1] = d[2] = d[3] = 0; }
            }
    }

    void applyMask(Layer& layer, const Node& mask, const Mat& m) {
        Layer drawn(n);
        Style st;
        inherit(mask, st);
        for (const auto& kid : mask.kids) draw(*kid, st, m, drawn);
        clearOutside(drawn, mask, m);
        const std::string* type = mask.attr("mask-type");
        const bool byAlpha = type && *type == "alpha";
        for (size_t i = 0; i < layer.px.size(); i += 4) {
            const float* v = &drawn.px[i];
            const float k = byAlpha ? v[3] : 0.2125f * v[0] + 0.7154f * v[1] + 0.0721f * v[2];
            for (int c = 0; c < 4; ++c) layer.px[i + c] *= k;
        }
    }

    void applyClip(Layer& layer, const Node& clip, const Mat& m) {
        Layer drawn(n);
        Style st;
        st.fill = "white";
        for (const auto& kid : clip.kids) draw(*kid, st, m, drawn);
        for (size_t i = 0; i < layer.px.size(); i += 4)
            for (int c = 0; c < 4; ++c) layer.px[i + c] *= drawn.px[i + 3];
    }

    static void blur(Layer& layer, float sigma) {
        if (sigma <= 0) return;
        const int radius = std::max(1, int(std::ceil(sigma * 3))), n = layer.n;
        std::vector<float> kernel(size_t(radius) * 2 + 1);
        float total = 0;
        for (int i = -radius; i <= radius; ++i) total += kernel[i + radius] = std::exp(-0.5f * i * i / (sigma * sigma));
        for (float& k : kernel) k /= total;
        Layer pass(n);
        for (int y = 0; y < n; ++y)
            for (int x = 0; x < n; ++x) {
                float* out = pass.at(x, y);
                for (int i = std::max(-radius, -x); i <= std::min(radius, n - 1 - x); ++i) {
                    const float* in = layer.at(x + i, y);
                    for (int c = 0; c < 4; ++c) out[c] += in[c] * kernel[i + radius];
                }
            }
        std::fill(layer.px.begin(), layer.px.end(), 0.0f);
        for (int y = 0; y < n; ++y)
            for (int x = 0; x < n; ++x) {
                float* out = layer.at(x, y);
                for (int i = std::max(-radius, -y); i <= std::min(radius, n - 1 - y); ++i) {
                    const float* in = pass.at(x, y + i);
                    for (int c = 0; c < 4; ++c) out[c] += in[c] * kernel[i + radius];
                }
            }
    }

    // The primitives Figma writes for drop shadows, inner shadows and layer blur. Colors stay in sRGB, as Figma asks.
    Layer applyFilter(const Layer& source, const Node& filter, const Mat& m) const {
        Layer current = source;
        std::map<std::string, Layer> results;
        auto input = [&](const std::string* name) -> Layer {
            if (!name || *name == "SourceGraphic") return name ? source : current;
            if (*name == "SourceAlpha") {
                Layer alpha = source;
                for (size_t i = 0; i < alpha.px.size(); i += 4) alpha.px[i] = alpha.px[i + 1] = alpha.px[i + 2] = 0;
                return alpha;
            }
            auto it = results.find(*name);
            return it == results.end() ? current : it->second;
        };
        for (const auto& kid : filter.kids) {
            const Node& f = *kid;
            Layer in = input(f.attr("in"));
            if (f.tag == "feFlood") {
                const std::string* color = f.attr("flood-color");
                const Rgb c = color ? parseColor(*color) : Rgb{};
                const float a = f.num("flood-opacity", 1);
                for (size_t i = 0; i < in.px.size(); i += 4) { in.px[i] = c.r * a; in.px[i + 1] = c.g * a; in.px[i + 2] = c.b * a; in.px[i + 3] = a; }
            } else if (f.tag == "feColorMatrix") {
                const std::string* text = f.attr("values");
                const std::vector<float> v = text ? numberList(text->c_str()) : std::vector<float>{};
                if (v.size() == 20)
                    for (size_t i = 0; i < in.px.size(); i += 4) {
                        float* p = &in.px[i];
                        const float a = p[3], u[4] = {a > 0 ? p[0] / a : 0, a > 0 ? p[1] / a : 0, a > 0 ? p[2] / a : 0, a};
                        float o[4];
                        for (int r = 0; r < 4; ++r) o[r] = std::clamp(v[r * 5] * u[0] + v[r * 5 + 1] * u[1] + v[r * 5 + 2] * u[2] + v[r * 5 + 3] * u[3] + v[r * 5 + 4], 0.0f, 1.0f);
                        p[0] = o[0] * o[3]; p[1] = o[1] * o[3]; p[2] = o[2] * o[3]; p[3] = o[3];
                    }
            } else if (f.tag == "feOffset") {
                const int dx = (int)std::lround(f.num("dx") * m.scale()), dy = (int)std::lround(f.num("dy") * m.scale());
                Layer moved(n);
                for (int y = 0; y < n; ++y)
                    for (int x = 0; x < n; ++x) {
                        const int sx = x - dx, sy = y - dy;
                        if (sx < 0 || sy < 0 || sx >= n || sy >= n) continue;
                        const float* s = in.at(sx, sy);
                        std::copy(s, s + 4, moved.at(x, y));
                    }
                in = std::move(moved);
            } else if (f.tag == "feGaussianBlur") {
                blur(in, f.num("stdDeviation") * m.scale());
            } else if (f.tag == "feComposite") {
                const Layer other = input(f.attr("in2"));
                const std::string* op = f.attr("operator");
                const bool out = op && *op == "out", inside = op && *op == "in";
                if (out || inside) {
                    for (size_t i = 0; i < in.px.size(); i += 4) {
                        const float k = out ? 1 - other.px[i + 3] : other.px[i + 3];
                        for (int c = 0; c < 4; ++c) in.px[i + c] *= k;
                    }
                } else {
                    Layer under = other;
                    composite(under, in, "normal");
                    in = std::move(under);
                }
            } else if (f.tag == "feBlend") {
                Layer under = input(f.attr("in2"));
                const std::string* mode = f.attr("mode");
                composite(under, in, mode ? *mode : "normal");
                in = std::move(under);
            } else {
                continue;
            }
            if (const std::string* name = f.attr("result")) results.insert_or_assign(*name, in);
            current = std::move(in);
        }
        clearOutside(current, filter, m);
        return current;
    }

    void drawContents(const Node& node, const Style& st, const Mat& m, Layer& out) {
        const std::string& tag = node.tag;
        if (tag == "svg" || tag == "g") {
            for (const auto& kid : node.kids) draw(*kid, st, m, out);
        } else if (tag == "use") {
            const std::string* href = node.attr("xlink:href");
            if (!href) href = node.attr("href");
            if (const Node* target = reference(href)) draw(*target, st, m * Mat{1, 0, 0, 1, node.num("x"), node.num("y")}, out);
        } else if (tag == "path") {
            if (const std::string* d = node.attr("d")) drawShape(parsePath(*d, steps), st, m, out);
        } else if (tag == "rect") {
            drawShape(rectShape(node, steps), st, m, out);
        } else if (tag == "circle") {
            drawShape(ellipseShape(node.num("cx"), node.num("cy"), node.num("r"), node.num("r"), steps), st, m, out);
        } else if (tag == "ellipse") {
            drawShape(ellipseShape(node.num("cx"), node.num("cy"), node.num("rx"), node.num("ry"), steps), st, m, out);
        }
    }

    void draw(const Node& node, Style st, const Mat& parent, Layer& out) {
        const std::string& tag = node.tag;
        if (tag == "defs" || tag == "mask" || tag == "clipPath" || tag == "filter" || tag == "linearGradient" || tag == "radialGradient") return;
        if (depth > 16) return; // a use element pointing at itself
        ++depth;
        inherit(node, st);
        const std::string* transform = node.attr("transform");
        const Mat m = transform ? parent * parseTransform(*transform) : parent;
        const Node* mask = reference(node.attr("mask"));
        const Node* clip = reference(node.attr("clip-path"));
        const Node* filter = reference(node.attr("filter"));
        const float opacity = node.num("opacity", 1);
        const std::string* blend = node.attr("mix-blend-mode");
        const bool blended = blend && *blend != "normal";
        if (mask || clip || filter || blended || opacity < 1) {
            // These all apply to the element as a whole, so it's drawn apart first.
            Layer layer(n);
            drawContents(node, st, m, layer);
            if (filter) layer = applyFilter(layer, *filter, m);
            if (mask) applyMask(layer, *mask, m);
            if (clip) applyClip(layer, *clip, m);
            if (opacity < 1) for (float& v : layer.px) v *= opacity;
            composite(out, layer, blended ? *blend : "normal");
        } else {
            drawContents(node, st, m, out);
        }
        --depth;
    }
};

const Node* findSvg(const Node& node) {
    if (node.tag == "svg") return &node;
    for (const auto& kid : node.kids)
        if (const Node* found = findSvg(*kid)) return found;
    return nullptr;
}

// --- Disk cache of drawn icons ---
// The file is read whole the first time, and each new drawing is appended. Records: magic, key, size, the pixels'
// checksum, then size*size*4 bytes. A record cut short or failing its checksum ends the reading (a crash mid-write).
namespace cache {
const uint32_t kMagic = 0x4E434941; // "AICN"
const uintmax_t kLimit = 64ull << 20; // past this, stale drawings of edited SVGs have piled up: start over
std::unordered_map<uint64_t, std::vector<unsigned char>> entries; // empty pixels: on disk, already handed out
std::string path;
bool loaded = false;
uint64_t fnv(const void* data, size_t n, uint64_t h = 1469598103934665603ull) {
    for (size_t i = 0; i < n; ++i) { h ^= ((const unsigned char*)data)[i]; h *= 1099511628211ull; }
    return h;
}
uint64_t keyOf(const std::string& text, int size) { return fnv(&size, sizeof(size), fnv(text.data(), text.size())); }
uint32_t checksum(const std::vector<unsigned char>& px) { const uint64_t h = fnv(px.data(), px.size()); return uint32_t(h ^ (h >> 32)); }
void load(const std::string& folder) {
    if (loaded) return;
    loaded = true;
    if (folder.empty()) return;
    const char* stamp = __TIMESTAMP__; // this file's last change
    char name[48];
    std::snprintf(name, sizeof(name), "icons-%016llx.cache", (unsigned long long)fnv(stamp, std::strlen(stamp)));
    const std::filesystem::path dir(folder);
    path = (dir / name).string();
    std::error_code ec;
    for (const auto& e : std::filesystem::directory_iterator(dir, ec)) { // the caches of other rasterizers
        const std::string other = e.path().filename().string();
        if (other.rfind("icons-", 0) == 0 && e.path().extension() == ".cache" && other != name) std::filesystem::remove(e.path(), ec);
    }
    if (std::filesystem::file_size(path, ec) > kLimit && !ec) { std::filesystem::remove(path, ec); return; }
    std::ifstream file(path, std::ios::binary);
    const std::vector<unsigned char> data((std::istreambuf_iterator<char>(file)), std::istreambuf_iterator<char>());
    file.close();
    const size_t head = 20;
    size_t at = 0;
    while (at + head <= data.size()) {
        uint32_t magic, size, sum;
        uint64_t key;
        std::memcpy(&magic, &data[at], 4); std::memcpy(&key, &data[at + 4], 8);
        std::memcpy(&size, &data[at + 12], 4); std::memcpy(&sum, &data[at + 16], 4);
        if (magic != kMagic || size == 0 || size > 4096) break;
        const size_t bytes = size_t(size) * size * 4;
        if (at + head + bytes > data.size()) break;
        std::vector<unsigned char> px(data.begin() + at + head, data.begin() + at + head + bytes);
        if (checksum(px) != sum) break;
        entries[key] = std::move(px);
        at += head + bytes;
    }
    // A bad tail goes, or every record appended after it would sit past where reading stops.
    if (at < data.size()) std::filesystem::resize_file(path, at, ec);
}
bool find(uint64_t key, int size, std::vector<unsigned char>& px) {
    auto it = entries.find(key);
    if (it == entries.end() || it->second.size() != size_t(size) * size * 4) return false;
    px = std::move(it->second); // the caller makes a texture of it once; the key stays, as one that's on disk
    it->second.clear();
    it->second.shrink_to_fit();
    return true;
}
void store(uint64_t key, int size, const std::vector<unsigned char>& px) {
    if (path.empty() || !entries.emplace(key, std::vector<unsigned char>()).second) return; // on disk already
    std::vector<unsigned char> record(20 + px.size());
    const uint32_t s = (uint32_t)size, sum = checksum(px);
    std::memcpy(&record[0], &kMagic, 4); std::memcpy(&record[4], &key, 8);
    std::memcpy(&record[12], &s, 4); std::memcpy(&record[16], &sum, 4);
    std::memcpy(&record[20], px.data(), px.size());
    // Kept open: opening it for each icon cost more than drawing it. Append mode puts each write at the end as it is
    // then, and one write per record, flushed, keeps another Argon's records from interleaving with these.
    static std::ofstream file(path, std::ios::binary | std::ios::app);
    file.write((const char*)record.data(), (std::streamsize)record.size());
    file.flush();
}
} // namespace cache

} // namespace

bool rasterizeSvgCached(const std::string& text, int size, std::vector<unsigned char>& rgba, const std::string& folder, bool& cached) {
    cached = false;
    cache::load(folder);
    const uint64_t key = cache::keyOf(text, size);
    if (cache::find(key, size, rgba)) { cached = true; return true; }
    if (!rasterizeSvg(text, size, rgba)) return false;
    cache::store(key, size, rgba);
    return true;
}

bool rasterizeSvg(const std::string& text, int size, std::vector<unsigned char>& rgba) {
    const std::unique_ptr<Node> root = parseXml(text);
    const Node* svg = findSvg(*root);
    if (!svg || size <= 0) return false;
    float vx = 0, vy = 0, vw = svg->num("width", 24), vh = svg->num("height", 24);
    if (const std::string* box = svg->attr("viewBox")) {
        const std::vector<float> v = numberList(box->c_str());
        if (v.size() == 4) { vx = v[0]; vy = v[1]; vw = v[2]; vh = v[3]; }
    }
    if (vw <= 0 || vh <= 0) return false;
    Doc doc;
    doc.n = size * kSamples;
    doc.steps = std::clamp(size / 2, 12, 48);
    doc.index(*root);
    const float scale = float(doc.n) / std::max(vw, vh);
    Layer out(doc.n);
    doc.draw(*svg, Style{}, Mat{scale, 0, 0, scale, -vx * scale, -vy * scale}, out);
    rgba.assign(size_t(size) * size * 4, 0);
    for (int y = 0; y < size; ++y)
        for (int x = 0; x < size; ++x) {
            float sum[4] = {0, 0, 0, 0};
            for (int j = 0; j < kSamples; ++j)
                for (int i = 0; i < kSamples; ++i) {
                    const float* p = out.at(x * kSamples + i, y * kSamples + j);
                    for (int c = 0; c < 4; ++c) sum[c] += p[c];
                }
            const float count = kSamples * kSamples, a = sum[3] / count;
            unsigned char* d = &rgba[(size_t(y) * size + x) * 4];
            if (a <= 0) continue;
            for (int c = 0; c < 3; ++c) d[c] = (unsigned char)std::lround(std::clamp(sum[c] / count / a, 0.0f, 1.0f) * 255);
            d[3] = (unsigned char)std::lround(std::clamp(a, 0.0f, 1.0f) * 255);
        }
    return true;
}

std::string svgFitToDrawing(const std::string& text) {
    const int n = 512;
    std::vector<unsigned char> rgba;
    if (!rasterizeSvg(text, n, rgba)) return text;
    int x0 = n, y0 = n, x1 = -1, y1 = -1;
    for (int y = 0; y < n; ++y)
        for (int x = 0; x < n; ++x)
            if (rgba[(size_t(y) * n + x) * 4 + 3] > 8) { x0 = std::min(x0, x); y0 = std::min(y0, y); x1 = std::max(x1, x); y1 = std::max(y1, y); }
    const size_t at = text.find("viewBox=\"");
    if (x1 < 0 || at == std::string::npos) return text;
    const size_t end = text.find('"', at + 9);
    const std::vector<float> v = numberList(text.substr(at + 9, end - at - 9).c_str());
    if (v.size() != 4 || v[2] <= 0 || v[3] <= 0) return text;
    const float k = std::max(v[2], v[3]) / n; // rasterizeSvg scales the longer side to the image
    const float side = std::max(x1 - x0 + 1, y1 - y0 + 1) * k * 1.08f; // 4% margin each side
    const float cx = v[0] + (x0 + x1 + 1) * 0.5f * k, cy = v[1] + (y0 + y1 + 1) * 0.5f * k;
    char box[128];
    std::snprintf(box, sizeof box, "%g %g %g %g", cx - side / 2, cy - side / 2, side, side);
    return text.substr(0, at + 9) + box + text.substr(end);
}

bool svgToIco(const std::string& text, std::vector<unsigned char>& out) {
    auto put16 = [](std::vector<unsigned char>& o, unsigned v) { o.push_back(v & 255); o.push_back((v >> 8) & 255); };
    auto put32 = [](std::vector<unsigned char>& o, unsigned v) { for (int i = 0; i < 4; ++i) o.push_back((v >> (8 * i)) & 255); };
    const int sizes[] = {16, 20, 24, 32, 40, 48, 64, 128, 256};
    const int count = (int)(sizeof(sizes) / sizeof(sizes[0]));
    // Each image as an icon stores it: a bitmap header, the pixels bottom row first in BGRA, then a 1-bit mask that
    // the alpha makes redundant, left empty.
    std::vector<std::vector<unsigned char>> images;
    for (int size : sizes) {
        std::vector<unsigned char> rgba;
        if (!rasterizeSvg(text, size, rgba)) return false;
        std::vector<unsigned char> img;
        put32(img, 40); put32(img, size); put32(img, size * 2); // the height counts the mask too
        put16(img, 1); put16(img, 32); put32(img, 0);
        const unsigned maskRow = ((size + 31) / 32) * 4;
        put32(img, size * size * 4 + maskRow * size);
        put32(img, 0); put32(img, 0); put32(img, 0); put32(img, 0);
        for (int y = size - 1; y >= 0; --y)
            for (int x = 0; x < size; ++x) {
                const unsigned char* p = &rgba[(size_t(y) * size + x) * 4];
                img.push_back(p[2]); img.push_back(p[1]); img.push_back(p[0]); img.push_back(p[3]);
            }
        img.insert(img.end(), size_t(maskRow) * size, 0);
        images.push_back(std::move(img));
    }
    out.clear();
    put16(out, 0); put16(out, 1); put16(out, count);
    unsigned offset = 6 + 16 * count;
    for (int i = 0; i < count; ++i) {
        out.push_back(sizes[i] >= 256 ? 0 : (unsigned char)sizes[i]);
        out.push_back(sizes[i] >= 256 ? 0 : (unsigned char)sizes[i]);
        out.push_back(0); out.push_back(0);
        put16(out, 1); put16(out, 32);
        put32(out, (unsigned)images[i].size());
        put32(out, offset);
        offset += (unsigned)images[i].size();
    }
    for (const auto& img : images) out.insert(out.end(), img.begin(), img.end());
    return true;
}
