#include "mathtext.h"

#include "latex.h"

#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <map>
#include <memory>

namespace {
// ImGui sizes a font by its height from ascent to descent, and TeX by its em.
float heightPerEm(const std::string& file) {
    std::ifstream in(file, std::ios::binary);
    const std::string d((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    auto u16 = [&](size_t i) -> int { return i + 2 <= d.size() ? (unsigned char)d[i] << 8 | (unsigned char)d[i + 1] : 0; };
    auto u32 = [&](size_t i) -> size_t { return (size_t)u16(i) << 16 | (size_t)u16(i + 2); };
    int em = 0, height = 0;
    for (int k = 0; k < u16(4); ++k) {
        const size_t rec = 12 + 16 * (size_t)k;
        if (rec + 16 > d.size()) break;
        const std::string tag = d.substr(rec, 4);
        if (tag == "head") em = u16(u32(rec + 8) + 18);
        if (tag == "hhea") height = (int16_t)u16(u32(rec + 8) + 4) - (int16_t)u16(u32(rec + 8) + 6);
    }
    return em > 0 && height > 0 ? (float)height / em : 1.0f;
}
std::string utf8(const std::wstring& t) {
    std::string out;
    for (wchar_t w : t) {
        const unsigned c = w;
        if (c < 0x80) out += (char)c;
        else if (c < 0x800) { out += (char)(0xC0 | c >> 6); out += (char)(0x80 | (c & 63)); }
        else { out += (char)(0xE0 | c >> 12); out += (char)(0x80 | (c >> 6 & 63)); out += (char)(0x80 | (c & 63)); }
    }
    return out;
}

struct MathFont : tex::Font {
    ImFont* font = nullptr; // none: the app's own
    float perEm = 1, size = 1;
    float getSize() const override { return size; }
    tex::sptr<tex::Font> deriveFont(int) const override { return tex::sptr<tex::Font>(new MathFont(*this)); }
    bool operator==(const tex::Font& f) const override { const MathFont& o = static_cast<const MathFont&>(f); return o.font == font && o.size == size; }
    bool operator!=(const tex::Font& f) const override { return !(*this == f); }
    ImFont* use() const { return font ? font : ImGui::GetFont(); }
};

struct Painter : tex::Graphics2D {
    ImDrawList* dl = nullptr;
    float x0 = 0, y0 = 0, scaleX = 1, scaleY = 1;
    tex::color tint = tex::black;
    tex::Stroke stroke;
    const tex::Font* font = nullptr;

    ImVec2 at(float x, float y) const { return ImVec2(x0 + x * scaleX, y0 + y * scaleY); }
    ImU32 col() const { return IM_COL32(tint >> 16 & 255, tint >> 8 & 255, tint & 255, tint >> 24 & 255); }
    float pen() const { return std::max(1.0f, stroke.lineWidth * scaleX); }
    void setColor(tex::color c) override { tint = c; }
    tex::color getColor() const override { return tint; }
    void setStroke(const tex::Stroke& s) override { stroke = s; }
    const tex::Stroke& getStroke() const override { return stroke; }
    void setStrokeWidth(float w) override { stroke.lineWidth = w; }
    const tex::Font* getFont() const override { return font; }
    void setFont(const tex::Font* f) override { font = f; }
    void translate(float dx, float dy) override { x0 += dx * scaleX; y0 += dy * scaleY; }
    void scale(float x, float y) override { scaleX *= x; scaleY *= y; }
    void rotate(float) override {} // only \rotatebox turns anything
    void rotate(float, float, float) override {}
    void reset() override { scaleX = scaleY = 1; }
    float sx() const override { return scaleX; }
    float sy() const override { return scaleY; }
    void drawChar(wchar_t c, float x, float y) override { drawText(std::wstring(1, c), x, y); }
    void drawText(const std::wstring& t, float x, float y) override {
        const MathFont* f = static_cast<const MathFont*>(font);
        if (!f) return;
        const float size = f->size * f->perEm * std::abs(scaleY);
        if (size < 1) return;
        ImFontBaked* baked = f->use()->GetFontBaked(size);
        const ImVec2 p = at(x, y);
        const std::string s = utf8(t);
        dl->AddText(f->use(), size, ImVec2(std::round(p.x), std::round(p.y - baked->Ascent * size / baked->Size)), col(), s.c_str());
    }
    void drawLine(float x1, float y1, float x2, float y2) override { dl->AddLine(at(x1, y1), at(x2, y2), col(), pen()); }
    void drawRect(float x, float y, float w, float h) override { dl->AddRect(at(x, y), at(x + w, y + h), col(), 0, 0, pen()); }
    void fillRect(float x, float y, float w, float h) override { // on whole pixels, so a fraction's bar is one crisp line
        const ImVec2 p = at(x, y);
        const float tall = std::max(1.0f, std::round(h * scaleY)), wide = std::max(1.0f, w * scaleX), top = std::round(p.y);
        dl->AddRectFilled(ImVec2(p.x, top), ImVec2(p.x + wide, top + tall), col());
    }
    void drawRoundRect(float x, float y, float w, float h, float rx, float) override { dl->AddRect(at(x, y), at(x + w, y + h), col(), rx * scaleX, 0, pen()); }
    void fillRoundRect(float x, float y, float w, float h, float rx, float) override { dl->AddRectFilled(at(x, y), at(x + w, y + h), col(), rx * scaleX); }
};

struct Words : tex::TextLayout { // text TeX has no font for
    std::wstring text;
    tex::sptr<tex::Font> font;
    void getBounds(tex::Rect& r) override {
        const MathFont* f = static_cast<const MathFont*>(font.get());
        const ImVec2 size = f->use()->CalcTextSizeA(64, 1e9f, 0, utf8(text).c_str());
        const float k = f->size * f->perEm / 64;
        r.x = 0; r.w = size.x * k; r.h = size.y * k; r.y = -r.h * 0.78f;
    }
    void draw(tex::Graphics2D& g, float x, float y) override { const tex::Font* was = g.getFont(); g.setFont(font.get()); g.drawText(text, x, y); g.setFont(was); }
};

bool g_started = false;
std::map<std::pair<std::string, float>, std::unique_ptr<tex::TeXRender>> g_made;
std::map<std::pair<std::string, float>, std::string> g_wrong;

tex::TeXRender* made(const std::string& latex, float px, std::string* why) {
    if (!g_started) { if (why) *why = "the equation fonts are missing"; return nullptr; }
    const auto key = std::make_pair(latex, px);
    if (auto it = g_made.find(key); it != g_made.end()) return it->second.get();
    if (auto it = g_wrong.find(key); it != g_wrong.end()) { if (why) *why = it->second; return nullptr; }
    if (g_made.size() > 300) g_made.clear();
    if (g_wrong.size() > 300) g_wrong.clear();
    try {
        return (g_made[key] = std::unique_ptr<tex::TeXRender>(tex::LaTeX::parse(tex::utf82wide(latex), 100000, px, px / 3, tex::black))).get();
    } catch (const std::exception& e) {
        g_made.erase(key);
        g_wrong[key] = e.what();
        if (why) *why = e.what();
        return nullptr;
    }
}
} // namespace

tex::Font* tex::Font::create(const std::string& file, float size) {
    MathFont* f = new MathFont;
    f->size = size;
    static std::map<std::string, std::pair<ImFont*, float>> loaded;
    auto it = loaded.find(file);
    if (it == loaded.end()) {
        std::error_code e;
        ImFont* font = std::filesystem::exists(file, e) ? ImGui::GetIO().Fonts->AddFontFromFileTTF(file.c_str(), 20) : nullptr;
        it = loaded.insert({file, {font, heightPerEm(file)}}).first;
    }
    f->font = it->second.first;
    f->perEm = f->font ? it->second.second : 1.2f;
    return f;
}
tex::sptr<tex::Font> tex::Font::_create(const std::string&, int, float size) {
    MathFont* f = new MathFont;
    f->size = size;
    f->perEm = 1.2f;
    return tex::sptr<tex::Font>(f);
}
tex::sptr<tex::TextLayout> tex::TextLayout::create(const std::wstring& src, const tex::sptr<tex::Font>& font) {
    Words* w = new Words;
    w->text = src;
    w->font = font;
    return tex::sptr<tex::TextLayout>(w);
}

namespace mathtext {
bool start(const std::string& folder) {
    std::error_code e;
    if (g_started || !std::filesystem::exists(folder + "/.clatexmath-res_root", e)) return g_started;
    try { tex::LaTeX::init(folder); g_started = true; } catch (const std::exception&) {}
    return g_started;
}
bool measure(const std::string& latex, float px, ImVec2& size, std::string* why) {
    tex::TeXRender* r = made(latex, px, why);
    if (!r) return false;
    size = ImVec2((float)r->getWidth(), (float)r->getHeight());
    return true;
}
void draw(ImDrawList* dl, ImVec2 topLeft, const std::string& latex, float px, ImU32 color) {
    tex::TeXRender* r = made(latex, px, nullptr);
    if (!r) return;
    r->setForeground((color >> IM_COL32_A_SHIFT & 255) << 24 | (color >> IM_COL32_R_SHIFT & 255) << 16 | (color >> IM_COL32_G_SHIFT & 255) << 8 | (color >> IM_COL32_B_SHIFT & 255));
    Painter p;
    p.dl = dl;
    p.x0 = std::round(topLeft.x);
    p.y0 = std::round(topLeft.y);
    r->draw(p, 0, 0);
}
} // namespace mathtext