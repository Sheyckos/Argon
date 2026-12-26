// Sketch text: letters' outlines from a TrueType or OpenType font (FreeType, from OpenCascade's bundle), laid along a
// guide curve as lines and Beziers the sketch owns. Each letter is placed whole, turned to the guide at its middle, so
// its curves stay exact; the solver never sees them (see solveSketch), and skApplyTexts puts them back after any change.
#include "model.h"

#include <ft2build.h>
#include FT_FREETYPE_H
#include FT_OUTLINE_H

#include <windows.h>

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <map>
#include <mutex>
#include <set>

namespace anvil {
namespace {
const double kPi = 3.14159265358979323846;

// A piece of a letter's outline in font units: 2 points a line, 3 a quadratic Bezier, 4 a cubic.
struct GlyphSeg { int n = 2; double x[4] = {}, y[4] = {}; };
struct Glyph { double advance = 0; std::vector<std::vector<GlyphSeg>> contours; };
struct FontData {
    std::vector<unsigned char> bytes; // FreeType reads the face from here, so it lives as long as the face
    FT_Face face = nullptr;
    double capHeight = 0;
    std::map<char32_t, Glyph> glyphs;
};
std::mutex g_fontLock; // FreeType faces aren't safe to share between threads, and rebuilds can run on several
FT_Library g_ft = nullptr;
std::map<std::string, FontData> g_fonts;

std::filesystem::path exeFolder() {
    wchar_t buf[MAX_PATH];
    const DWORD n = GetModuleFileNameW(nullptr, buf, MAX_PATH);
    return std::filesystem::path(std::wstring(buf, n)).parent_path();
}
std::filesystem::path fontPath(const std::string& file) {
    if (file.empty()) return {};
    const std::filesystem::path name = std::filesystem::u8path(file);
    std::error_code ec;
    if (name.is_absolute()) return std::filesystem::exists(name, ec) ? name : std::filesystem::path();
    for (const std::filesystem::path& dir : {exeFolder(), exeFolder() / "fonts"}) if (std::filesystem::exists(dir / name, ec)) return dir / name;
    wchar_t windows[MAX_PATH];
    const UINT n = GetWindowsDirectoryW(windows, MAX_PATH);
    const std::filesystem::path sys = std::filesystem::path(std::wstring(windows, n)) / "Fonts" / name;
    return std::filesystem::exists(sys, ec) ? sys : std::filesystem::path();
}

struct Decomposed { std::vector<std::vector<GlyphSeg>>* out; double lastX = 0, lastY = 0; };
int moveTo(const FT_Vector* to, void* user) {
    Decomposed& d = *(Decomposed*)user;
    d.out->emplace_back();
    d.lastX = (double)to->x; d.lastY = (double)to->y;
    return 0;
}
void addSeg(Decomposed& d, std::initializer_list<const FT_Vector*> pts) {
    GlyphSeg s;
    s.n = (int)pts.size() + 1;
    s.x[0] = d.lastX; s.y[0] = d.lastY;
    int i = 1;
    for (const FT_Vector* p : pts) { s.x[i] = (double)p->x; s.y[i] = (double)p->y; ++i; }
    d.lastX = s.x[s.n - 1]; d.lastY = s.y[s.n - 1];
    bool flat = true; // every point in one place: nothing to draw
    for (int k = 1; k < s.n; ++k) flat = flat && s.x[k] == s.x[0] && s.y[k] == s.y[0];
    if (!flat && !d.out->empty()) d.out->back().push_back(s);
}
int lineTo(const FT_Vector* to, void* user) { addSeg(*(Decomposed*)user, {to}); return 0; }
int conicTo(const FT_Vector* c, const FT_Vector* to, void* user) { addSeg(*(Decomposed*)user, {c, to}); return 0; }
int cubicTo(const FT_Vector* c1, const FT_Vector* c2, const FT_Vector* to, void* user) { addSeg(*(Decomposed*)user, {c1, c2, to}); return 0; }

// Call with g_fontLock held. Null with why if the font can't be read.
FontData* loadFont(const std::string& file, std::string& why) {
    auto it = g_fonts.find(file);
    if (it != g_fonts.end()) return it->second.face ? &it->second : nullptr;
    FontData& f = g_fonts[file];
    if (!g_ft && FT_Init_FreeType(&g_ft)) { why = "FreeType couldn't start."; return nullptr; }
    const std::filesystem::path path = fontPath(file);
    if (path.empty()) { why = "The font " + file + " isn't installed."; return nullptr; }
    std::ifstream in(path, std::ios::binary);
    f.bytes.assign(std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>());
    if (f.bytes.empty() || FT_New_Memory_Face(g_ft, f.bytes.data(), (FT_Long)f.bytes.size(), 0, &f.face)) { f.face = nullptr; why = "The font " + file + " can't be read."; return nullptr; }
    FT_Select_Charmap(f.face, FT_ENCODING_UNICODE);
    // Capital height: what the text's height measures, from an H, else most of the ascender.
    f.capHeight = f.face->ascender * 0.7;
    if (FT_UInt index = FT_Get_Char_Index(f.face, 'H'); index && !FT_Load_Glyph(f.face, index, FT_LOAD_NO_SCALE | FT_LOAD_NO_HINTING | FT_LOAD_NO_BITMAP)) {
        FT_BBox box;
        FT_Outline_Get_CBox(&f.face->glyph->outline, &box);
        if (box.yMax > 0) f.capHeight = (double)box.yMax;
    }
    if (f.capHeight <= 0) f.capHeight = f.face->units_per_EM * 0.7;
    return &f;
}
const Glyph& glyphOf(FontData& f, char32_t ch) {
    auto it = f.glyphs.find(ch);
    if (it != f.glyphs.end()) return it->second;
    Glyph& gl = f.glyphs[ch];
    FT_UInt index = FT_Get_Char_Index(f.face, ch);
    if (!index && ch != ' ') index = FT_Get_Char_Index(f.face, '?');
    if (FT_Load_Glyph(f.face, index, FT_LOAD_NO_SCALE | FT_LOAD_NO_HINTING | FT_LOAD_NO_BITMAP)) return gl;
    gl.advance = (double)f.face->glyph->advance.x;
    if (f.face->glyph->format != FT_GLYPH_FORMAT_OUTLINE) return gl;
    FT_Outline_Funcs funcs{};
    funcs.move_to = moveTo; funcs.line_to = lineTo; funcs.conic_to = conicTo; funcs.cubic_to = cubicTo;
    Decomposed d{&gl.contours};
    FT_Outline_Decompose(&f.face->glyph->outline, &funcs, &d);
    // A loop needs two pieces at least, and two lines there and back enclose nothing.
    gl.contours.erase(std::remove_if(gl.contours.begin(), gl.contours.end(), [](const std::vector<GlyphSeg>& c) { return c.size() < 2 || (c.size() == 2 && c[0].n == 2 && c[1].n == 2); }), gl.contours.end());
    return gl;
}
std::u32string decodeUtf8(const std::string& s) {
    std::u32string out;
    for (size_t i = 0; i < s.size();) {
        const unsigned char c = (unsigned char)s[i];
        int extra = c < 0x80 ? 0 : (c >> 5) == 6 ? 1 : (c >> 4) == 14 ? 2 : (c >> 3) == 30 ? 3 : -1;
        if (extra < 0 || i + extra >= s.size() + (extra ? 0 : 1)) { ++i; continue; }
        char32_t v = extra == 0 ? c : extra == 1 ? c & 0x1F : extra == 2 ? c & 0x0F : c & 0x07;
        for (int k = 1; k <= extra; ++k) v = (v << 6) | ((unsigned char)s[i + k] & 0x3F);
        out += v;
        i += extra + 1;
    }
    return out;
}

// The guide as a polyline, with how far along it each point is for spacing letters; open ones carry straight on past
// their ends. That distance is measured on whichever side of the letters is shorter there, the guide or the line at
// their capitals' height, so letters on the inside of a bend keep their spacing where they crowd instead of colliding.
struct Guide {
    std::vector<double> x, y, len;
    bool closed = false;
    double total() const { return len.empty() ? 0 : len.back(); }
    void at(double d, double& px, double& py, double& tx, double& ty) const {
        const size_t n = x.size();
        if (closed && total() > 0) { d = std::fmod(d, total()); if (d < 0) d += total(); }
        size_t i = 0;
        if (d >= total()) i = n - 2;
        else if (d > 0) while (i + 2 < n && len[i + 1] < d) ++i;
        const double real = std::max(std::hypot(x[i + 1] - x[i], y[i + 1] - y[i]), 1e-300);
        tx = (x[i + 1] - x[i]) / real; ty = (y[i + 1] - y[i]) / real;
        if (d >= total() && !closed) { px = x[n - 1] + tx * (d - total()); py = y[n - 1] + ty * (d - total()); return; }
        if (d <= 0 && !closed) { px = x[0] + tx * d; py = y[0] + ty * d; return; }
        const double f = (d - len[i]) / std::max(len[i + 1] - len[i], 1e-300);
        px = x[i] + (x[i + 1] - x[i]) * f; py = y[i] + (y[i + 1] - y[i]) * f;
    }
    // side: +1 the letters stand left of the guide, -1 right; height: how far they reach.
    void measure(double side, double height) {
        const size_t n = x.size();
        std::vector<double> nx(n), ny(n);
        for (size_t k = 0; k < n; ++k) { // each point's normal, between its two pieces
            double sx = 0, sy = 0;
            auto add = [&](size_t a, size_t b) { const double l = std::max(std::hypot(x[b] - x[a], y[b] - y[a]), 1e-300); sx += (x[b] - x[a]) / l; sy += (y[b] - y[a]) / l; };
            if (k > 0) add(k - 1, k); else if (closed) add(n - 2, n - 1);
            if (k + 1 < n) add(k, k + 1); else if (closed) add(0, 1);
            const double l = std::max(std::hypot(sx, sy), 1e-300);
            nx[k] = -sy / l; ny[k] = sx / l;
        }
        len.assign(1, 0.0);
        for (size_t k = 0; k + 1 < n; ++k) {
            const double dx = x[k + 1] - x[k], dy = y[k + 1] - y[k], real = std::hypot(dx, dy);
            const double ox = dx + side * height * (nx[k + 1] - nx[k]), oy = dy + side * height * (ny[k + 1] - ny[k]);
            const double other = (ox * dx + oy * dy) / std::max(real, 1e-300); // along the guide: a tight bend can turn it back
            len.push_back(len.back() + std::min(real, std::max(other, 0.05 * real)));
        }
    }
};
bool guideOf(const Sketch& s, const SkText& t, Guide& g, double& alignLength) {
    std::vector<std::pair<double, double>> pts;
    const SkEntity* e = t.curve ? findEntity(s, t.curve) : nullptr;
    alignLength = 0;
    if (!e) {
        const SkPoint* a = t.anchor ? findPoint(s, t.anchor) : nullptr;
        const double ax = a ? a->x : 0, ay = a ? a->y : 0, r = t.angle * kPi / 180;
        pts = {{ax, ay}, {ax + std::cos(r), ay + std::sin(r)}};
    } else if (e->type == SkType::Line) {
        const SkPoint* a = findPoint(s, e->p0); const SkPoint* b = findPoint(s, e->p1);
        if (!a || !b) return false;
        pts = {{a->x, a->y}, {b->x, b->y}};
    } else if (e->type == SkType::Arc || e->type == SkType::Circle) {
        const SkPoint* c = findPoint(s, e->p0);
        if (!c) return false;
        double t0 = 0, t1 = 2 * kPi;
        if (e->type == SkType::Arc) {
            const SkPoint* a = findPoint(s, e->p1); const SkPoint* b = findPoint(s, e->p2);
            if (!a || !b) return false;
            t0 = std::atan2(a->y - c->y, a->x - c->x); t1 = std::atan2(b->y - c->y, b->x - c->x);
            if (t1 <= t0) t1 += 2 * kPi;
        } else g.closed = true;
        for (int k = 0; k <= 360; ++k) { const double a = t0 + (t1 - t0) * k / 360; pts.push_back({c->x + e->r * std::cos(a), c->y + e->r * std::sin(a)}); }
    } else if (e->type == SkType::Ellipse) {
        const SkPoint* c = findPoint(s, e->p0); const SkPoint* end = findPoint(s, e->p1);
        if (!c || !end) return false;
        const double ax = end->x - c->x, ay = end->y - c->y, l = std::max(std::hypot(ax, ay), 1e-12), sx = -ay / l * e->r, sy = ax / l * e->r;
        for (int k = 0; k <= 512; ++k) { const double a = 2 * kPi * k / 512; pts.push_back({c->x + ax * std::cos(a) + sx * std::sin(a), c->y + ay * std::cos(a) + sy * std::sin(a)}); }
        g.closed = true;
    } else if (e->type == SkType::Bezier || e->type == SkType::Nurbs) {
        std::vector<std::pair<double, double>> control;
        for (int id : skControlIds(*e)) { const SkPoint* p = findPoint(s, id); if (!p) return false; control.push_back({p->x, p->y}); }
        skControlCurve(e->type, control, control.size() == 2 ? 1 : 512, pts);
    } else skCurvePolyline(s, *e, pts);
    // Round curves are read clockwise, so the text stands outside them and reads left to right over the top.
    const bool round = e && (e->type == SkType::Arc || e->type == SkType::Circle || e->type == SkType::Ellipse);
    if (t.reverse != round) std::reverse(pts.begin(), pts.end());
    for (const auto& [px, py] : pts) {
        if (!g.x.empty() && std::hypot(px - g.x.back(), py - g.y.back()) < 1e-12) continue;
        g.len.push_back(g.x.empty() ? 0 : g.len.back() + std::hypot(px - g.x.back(), py - g.y.back()));
        g.x.push_back(px); g.y.push_back(py);
    }
    if (g.x.size() < 2) return false;
    if (g.closed && std::hypot(g.x.back() - g.x[0], g.y.back() - g.y[0]) > 1e-9) { g.x.push_back(g.x[0]); g.y.push_back(g.y[0]); }
    g.measure(t.below ? -1 : 1, t.height);
    if (e) alignLength = g.total();
    return true;
}

// What a text makes: points in order, and curves as indices into them (2 a line, 3 or 4 a Bezier).
struct Layout { std::vector<std::pair<double, double>> points; std::vector<std::vector<int>> curves; };
bool layoutText(const Sketch& s, const SkText& t, Layout& out, std::string& why) {
    Guide guide;
    double alignLength = 0;
    if (!guideOf(s, t, guide, alignLength)) { why = "Its guide curve has no length."; return false; }
    if (!(t.height > 0)) { why = "The height has to be above zero."; return false; }
    std::lock_guard<std::mutex> lock(g_fontLock);
    FontData* font = loadFont(t.font, why);
    if (!font) {
        std::string fallbackWhy;
        for (const SkFont& f : skFonts()) if ((font = loadFont(f.file, fallbackWhy))) break;
        if (!font) return false;
        why += " Another font is used instead.";
    }
    const double scale = t.height / font->capHeight;
    const std::u32string chars = decodeUtf8(t.text);
    // Along the baseline, in font units: each letter's start and advance.
    std::vector<double> starts;
    double pen = 0;
    const bool kerning = FT_HAS_KERNING(font->face);
    for (size_t i = 0; i < chars.size(); ++i) {
        if (i && kerning) {
            FT_Vector k{};
            if (!FT_Get_Kerning(font->face, FT_Get_Char_Index(font->face, chars[i - 1]), FT_Get_Char_Index(font->face, chars[i]), FT_KERNING_UNSCALED, &k)) pen += (double)k.x;
        }
        starts.push_back(pen);
        pen += glyphOf(*font, chars[i]).advance;
    }
    const double spacing = t.spacing;
    double width = 0;
    if (!chars.empty()) width = (starts.back() * spacing + glyphOf(*font, chars.back()).advance) * scale;
    const double s0 = t.align == 1 ? (alignLength - width) / 2 + t.at : t.align == 2 ? alignLength - width - t.at : t.at;
    const double lift = t.below ? -font->capHeight : 0;
    for (size_t i = 0; i < chars.size(); ++i) {
        const Glyph& gl = glyphOf(*font, chars[i]);
        if (gl.contours.empty()) continue;
        const double half = gl.advance / 2, mid = s0 + (starts[i] * spacing + half) * scale;
        double px, py, tx, ty;
        guide.at(mid, px, py, tx, ty);
        auto place = [&](double gx, double gy) {
            const double dx = (gx - half) * scale, dy = (gy + lift) * scale;
            return std::pair<double, double>{px + dx * tx - dy * ty, py + dx * ty + dy * tx};
        };
        for (const std::vector<GlyphSeg>& contour : gl.contours) {
            const int first = (int)out.points.size();
            out.points.push_back(place(contour[0].x[0], contour[0].y[0]));
            for (size_t k = 0; k < contour.size(); ++k) {
                const GlyphSeg& seg = contour[k];
                std::vector<int> curve{(int)out.points.size() - 1};
                for (int m = 1; m < seg.n - 1; ++m) { curve.push_back((int)out.points.size()); out.points.push_back(place(seg.x[m], seg.y[m])); }
                const bool last = k + 1 == contour.size();
                if (last) curve.push_back(first); // FreeType closes each contour back to where it began
                else { curve.push_back((int)out.points.size()); out.points.push_back(place(seg.x[seg.n - 1], seg.y[seg.n - 1])); }
                out.curves.push_back(curve);
            }
        }
    }
    if (out.curves.empty()) { why = chars.empty() ? "There's no text." : "These letters have no outline in this font."; return false; }
    return true;
}

void eraseItems(Sketch& s, const std::vector<int>& points, const std::vector<int>& curves) {
    std::set<int> gone(points.begin(), points.end());
    gone.insert(curves.begin(), curves.end());
    s.entities.erase(std::remove_if(s.entities.begin(), s.entities.end(), [&](const SkEntity& e) { return gone.count(e.id) > 0; }), s.entities.end());
    s.points.erase(std::remove_if(s.points.begin(), s.points.end(), [&](const SkPoint& p) { return gone.count(p.id) > 0; }), s.points.end());
    skDropConstraintsOn(s, [&](int id) { return gone.count(id) > 0; });
}

// Puts a text's letters where its settings say. The same letters keep their points' and curves' ids, so faces made
// from them keep their names. False if nothing moved, or with t.problem if it couldn't be laid out.
bool applyText(Sketch& s, SkText& t) {
    Layout lay;
    std::string why;
    if (!layoutText(s, t, lay, why)) { t.problem = why; return false; }
    t.problem = why; // a missing font still lays out, with another one
    bool same = lay.points.size() == t.points.size() && lay.curves.size() == t.curves.size();
    for (size_t i = 0; same && i < lay.curves.size(); ++i) {
        const SkEntity* e = findEntity(s, t.curves[i]);
        const std::vector<int>& c = lay.curves[i];
        same = e && (c.size() == 2 ? e->type == SkType::Line : e->type == SkType::Bezier && e->ctrl.size() == c.size() - 2);
        if (!same) break;
        same = e->p0 == t.points[c[0]] && e->p1 == t.points[c.back()];
        for (size_t k = 1; same && k + 1 < c.size(); ++k) same = e->ctrl[k - 1] == t.points[c[k]];
    }
    for (size_t i = 0; same && i < t.points.size(); ++i) same = findPoint(s, t.points[i]) != nullptr;
    if (same) {
        std::map<int, size_t> at;
        for (size_t i = 0; i < t.points.size(); ++i) at[t.points[i]] = i;
        bool moved = false;
        for (SkPoint& p : s.points) {
            auto it = at.find(p.id);
            if (it == at.end()) continue;
            const auto& q = lay.points[it->second];
            if (p.x != q.first || p.y != q.second) { p.x = q.first; p.y = q.second; moved = true; }
        }
        return moved;
    }
    eraseItems(s, t.points, t.curves);
    t.points.clear(); t.curves.clear();
    for (const auto& [x, y] : lay.points) t.points.push_back(skAddPoint(s, x, y));
    for (const std::vector<int>& c : lay.curves) {
        SkEntity e;
        e.id = s.nextId++;
        e.type = c.size() == 2 ? SkType::Line : SkType::Bezier;
        e.p0 = t.points[c[0]];
        e.p1 = t.points[c.back()];
        for (size_t k = 1; k + 1 < c.size(); ++k) e.ctrl.push_back(t.points[c[k]]);
        s.entities.push_back(e);
        t.curves.push_back(e.id);
    }
    return true;
}
} // namespace

std::vector<SkFont> skFonts() {
    // Argon's own, beside the app, then Windows' fonts whose letters are single outlines. Fonts made from variable ones
    // (Bahnschrift, Manrope before make_font.py merges it) draw letters as overlapping pieces, which don't make a valid solid, so they aren't offered.
    static const std::pair<const char*, const char*> known[] = {
        {"ArgonSans-Regular.ttf", "Argon Sans"}, {"ArgonSans-Medium.ttf", "Argon Sans Medium"}, {"ArgonSans-SemiBold.ttf", "Argon Sans SemiBold"}, {"ArgonSans-Bold.ttf", "Argon Sans Bold"},
        {"arial.ttf", "Arial"}, {"arialbd.ttf", "Arial Bold"}, {"ariali.ttf", "Arial Italic"},
        {"segoeui.ttf", "Segoe UI"}, {"segoeuib.ttf", "Segoe UI Bold"}, {"calibri.ttf", "Calibri"}, {"verdana.ttf", "Verdana"}, {"tahoma.ttf", "Tahoma"},
        {"times.ttf", "Times New Roman"}, {"timesbd.ttf", "Times New Roman Bold"}, {"georgia.ttf", "Georgia"}, {"cour.ttf", "Courier New"},
        {"consola.ttf", "Consolas"}, {"trebuc.ttf", "Trebuchet MS"}, {"impact.ttf", "Impact"}};
    static std::vector<SkFont> found = [] {
        std::vector<SkFont> out;
        for (const auto& [file, name] : known) if (!fontPath(file).empty()) out.push_back({file, name});
        return out;
    }();
    return found;
}

int skAddText(Sketch& s, const std::string& text, int curve, int anchor, double height, std::string* why) {
    SkText t;
    t.id = s.nextId++;
    t.text = text;
    t.curve = curve && findEntity(s, curve) ? curve : 0;
    t.anchor = t.curve ? 0 : anchor;
    t.height = height;
    if (!skFonts().empty()) t.font = skFonts()[0].file; // Argon Sans; SkText's own default is for parts saved before it
    if (!applyText(s, t) && t.curves.empty()) { if (why) *why = t.problem; return 0; }
    if (const SkEntity* e = findEntity(s, t.curve)) const_cast<SkEntity*>(e)->construction = true; // a guide, not part of the outline
    s.texts.push_back(t);
    return t.id;
}
const SkText* skTextOf(const Sketch& s, int item) {
    for (const SkText& t : s.texts)
        if (std::find(t.curves.begin(), t.curves.end(), item) != t.curves.end() || std::find(t.points.begin(), t.points.end(), item) != t.points.end()) return &t;
    return nullptr;
}
bool skIsTextItem(const Sketch& s, int item) { return skTextOf(s, item) != nullptr; }
bool skApplyTexts(Sketch& s) {
    bool changed = false;
    for (size_t i = 0; i < s.texts.size(); ++i) {
        SkText t = s.texts[i]; // applyText may add points and curves, which can't move the texts
        if (applyText(s, t)) changed = true;
        s.texts[i] = t;
    }
    return changed;
}
void skDeleteText(Sketch& s, int id) {
    for (size_t i = 0; i < s.texts.size(); ++i) {
        if (s.texts[i].id != id) continue;
        const SkText t = s.texts[i];
        s.texts.erase(s.texts.begin() + i);
        eraseItems(s, t.points, t.curves);
        return;
    }
}
} // namespace anvil
