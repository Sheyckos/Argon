// The material preview's picture, worked out on the CPU: a ball, a cube or an upright square on a
// checkered floor, as in the user's own Blender scene, lit by that scene's lamp or by the view's environment. See Design.md, "Material preview balls".
#pragma once
#include <vector>

namespace anvil {

enum class PreviewShape { Face, Ball, Cube };
const int kPreviewW = 288, kPreviewH = 178; // its pixels in the proportions of the scene's camera
struct PreviewSize {
    int w = kPreviewW, h = kPreviewH;
    bool alone = false; // the shape by itself, tight in the picture, for lists' icons: the floor shows only in reflections
    int threads = 0;    // to draw it with; 0: as many as suits
};
const int kPreviewSamples = 2;              // squared, for smooth outlines

// An environment kept small for it: levels each half the last for rough reflections, and directions picked toward its
// bright parts, each with its light over how likely it was picked. The exposure is already in.
struct PreviewLight {
    struct Level { int w = 0, h = 0; std::vector<float> rgb; };
    struct Sample { float d[3], c[3]; };
    std::vector<Level> levels;
    std::vector<Sample> samples;
    float lamp = 0; // the scene's lamp: how bright its surface is; 0 when it's off
    bool empty() const { return levels.empty(); }
};
PreviewLight previewLight(const std::vector<float>& rgb, int w, int h, float exposure); // equirectangular, z up
PreviewLight previewOwnLight(); // the scene's own: its lamp and its gray world

// A point of the shape a sample sees, on the shape's own axes, the ball's radius being 1; and the surface there, which
// the caller fills in (its normal bent, too).
struct PreviewPoint {
    int sample = 0; // y * w * kPreviewSamples + x
    float p[3], n[3], t[3], uv[2];
    float base[3] = {0.8f, 0.8f, 0.8f}, emit[3] = {0, 0, 0}, metal = 0, rough = 0.5f;
};
std::vector<PreviewPoint> previewPoints(PreviewShape shape, PreviewSize size = {});
// Linear RGB, w x h, rows from the top. Alone, a pixel's color is the shape's own; how much it covers is its share of points.
std::vector<float> previewRender(PreviewShape shape, const PreviewLight& light, const std::vector<PreviewPoint>& points, float transmission, float ior, PreviewSize size = {});

} // namespace anvil