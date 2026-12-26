// Draws LaTeX in ImGui, with MicroTeX and its Computer Modern fonts.
#pragma once
#include "imgui.h"
#include <string>

namespace mathtext {
bool start(const std::string& folder); // MicroTeX's res folder. Without it nothing draws, and measure says why
// px: the letters' size in pixels. False, and why, when the LaTeX can't be read.
bool measure(const std::string& latex, float px, ImVec2& size, std::string* why = nullptr);
void draw(ImDrawList* dl, ImVec2 topLeft, const std::string& latex, float px, ImU32 color);
} // namespace mathtext