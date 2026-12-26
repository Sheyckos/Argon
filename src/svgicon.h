#pragma once
#include <string>
#include <vector>

// Draws an SVG into a size x size image: RGBA bytes with straight alpha, top row first. It covers what Figma exports for
// icons: paths, basic shapes, gradients, masks, clip paths, drop shadows and blend modes. Returns false if there's no <svg>.
bool rasterizeSvg(const std::string& text, int size, std::vector<unsigned char>& rgba);
// rasterizeSvg through a disk cache in `folder`: one file, icons-<stamp>.cache, where the stamp is when svgicon.cpp
// last changed, so a change to the rasterizer draws every icon again (older caches are deleted). A record is found
// by a hash of the SVG's text and the size, so an edited SVG misses and is drawn again. `cached` says which it was.
bool rasterizeSvgCached(const std::string& text, int size, std::vector<unsigned char>& rgba, const std::string& folder, bool& cached);
// The SVG with its viewBox narrowed to a square around what it draws, with a small margin, so a small drawing in a big
// box fills an icon. Unchanged if it draws nothing or has no viewBox.
std::string svgFitToDrawing(const std::string& text);
// A Windows .ico file's bytes: the SVG drawn at every size Windows shows icons at (16 to 256). False if there's no <svg>.
bool svgToIco(const std::string& text, std::vector<unsigned char>& out);
