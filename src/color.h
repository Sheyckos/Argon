#pragma once
// Color math shared by the color picker, the plane shades and the tests. Colors are packed as ImGui packs them:
// R in the low byte, then G, B, A.
#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <string>

struct Color3 { float r, g, b; };
constexpr Color3 hexColor3(unsigned hex) { return {((hex >> 16) & 255) / 255.0f, ((hex >> 8) & 255) / 255.0f, (hex & 255) / 255.0f}; }

inline void rgbToHsv(Color3 c, float& h, float& s, float& v) {
    const float mx = std::max({c.r, c.g, c.b}), mn = std::min({c.r, c.g, c.b}), d = mx - mn;
    v = mx; s = mx > 0 ? d / mx : 0; h = 0;
    if (d > 0) {
        if (mx == c.r) h = std::fmod((c.g - c.b) / d + 6, 6.0f);
        else if (mx == c.g) h = (c.b - c.r) / d + 2;
        else h = (c.r - c.g) / d + 4;
        h /= 6;
    }
}
inline Color3 hsvToColor3(float h, float s, float v) {
    h = std::fmod(h + 1, 1.0f) * 6;
    const int i = (int)h % 6;
    const float f = h - std::floor(h), p = v * (1 - s), q = v * (1 - s * f), t = v * (1 - s * (1 - f));
    switch (i) { case 0: return {v, t, p}; case 1: return {q, v, p}; case 2: return {p, v, t}; case 3: return {p, q, v}; case 4: return {t, p, v}; default: return {v, p, q}; }
}
// HSL from and to HSB (HSV): same hue, only lightness and its saturation differ.
inline void hsvToHsl(float s, float v, float& sl, float& l) {
    l = v * (1 - s / 2);
    sl = l > 0 && l < 1 ? (v - l) / std::min(l, 1 - l) : 0;
}
inline void hslToHsv(float sl, float l, float& s, float& v) {
    v = l + sl * std::min(l, 1 - l);
    s = v > 0 ? 2 * (1 - l / v) : 0;
}

inline unsigned packColor(Color3 c, float a = 1) {
    auto byte = [](float x) { return (unsigned)std::lround(std::clamp(x, 0.0f, 1.0f) * 255); };
    return byte(c.r) | byte(c.g) << 8 | byte(c.b) << 16 | byte(a) << 24;
}
inline Color3 unpackColor(unsigned rgba) { return {(rgba & 255) / 255.0f, ((rgba >> 8) & 255) / 255.0f, ((rgba >> 16) & 255) / 255.0f}; }
inline float colorAlpha(unsigned rgba) { return (rgba >> 24) / 255.0f; }

// "#RRGGBB", or "#RRGGBBAA" when it isn't opaque.
inline std::string colorHex(unsigned rgba, bool withAlpha = false) {
    char text[16];
    if (withAlpha && (rgba >> 24) != 255) std::snprintf(text, sizeof text, "#%02X%02X%02X%02X", rgba & 255, (rgba >> 8) & 255, (rgba >> 16) & 255, rgba >> 24);
    else std::snprintf(text, sizeof text, "#%02X%02X%02X", rgba & 255, (rgba >> 8) & 255, (rgba >> 16) & 255);
    return text;
}
// Reads "#RGB", "RRGGBB", "#RRGGBBAA" and the like, with or without "#" and spaces. Alpha stays as it was unless given.
inline bool parseColorHex(const std::string& text, unsigned& rgba) {
    std::string h;
    for (char c : text) if (!std::isspace((unsigned char)c) && c != '#') h += c;
    for (char c : h) if (!std::isxdigit((unsigned char)c)) return false;
    if (h.size() == 3 || h.size() == 4) { std::string x; for (char c : h) { x += c; x += c; } h = x; }
    if (h.size() != 6 && h.size() != 8) return false;
    const unsigned long v = std::stoul(h, nullptr, 16);
    if (h.size() == 6) rgba = (unsigned)((v >> 16) & 255) | (unsigned)((v >> 8) & 255) << 8 | (unsigned)(v & 255) << 16 | (rgba & 0xFF000000u);
    else rgba = (unsigned)((v >> 24) & 255) | (unsigned)((v >> 16) & 255) << 8 | (unsigned)((v >> 8) & 255) << 16 | (unsigned)(v & 255) << 24;
    return true;
}
