// A GPU path tracer for the view's Rendered mode, as Blender's Cycles: light bouncing through the part, lit by the
// environment HDRI, with the part's own materials. It runs as an OpenGL 4.3 compute shader over a BVH of the triangles
// the view draws, and adds the samples each frame has time for until the image settles. See Design.md, "Rendered view".
#pragma once
#include <cstdint>
#include <string>
#include <vector>

namespace anvil {

struct BakeTexel; // shading.h

struct TraceTri {
    float p[3][3];  // corners
    float n[3][3];  // the corners' smooth normals, pointing out of the part
    float uv[3][2] = {}; // the corners' UVs, where the triangles come from the game mesh
    float piece = 0; // which piece it belongs to, for Object Info and Wood Knots (setPiece() in shading.cpp)
};
// A Principled-style material: colors are linear (not sRGB), as the shader uses them.
struct TraceMaterial {
    float color[3] = {0.8f, 0.8f, 0.8f};
    float metallic = 0, roughness = 0.5f, specular = 1, ior = 1.45f, transmission = 0;
    int graph = -1; // its nodes: the graph index in the code traceShaderCode was given; -1 for none
    bool operator==(const TraceMaterial& o) const;
};
// The ground under the part (sceneground.h): not a surface light bounces on, only what it catches: a faint white floor
// fading out from the center, the part's shade, and its mirror image fading with height. Floats only, compared as bytes.
struct TraceGround {
    float on = 0, n[3] = {0, 0, 1}, at = 0, center[3] = {0, 0, 0}; // points p with n . p = at; seen from the side n points to
    float floor = 0, floorReach = 1, shadow = 0, shadowReach = 1, reflect = 0, reflectReach = 1, blur = 0, white = 1;
};
struct TraceView {
    double eye[3], right[3], up[3], back[3]; // the camera: where it is and its axes (back points toward the viewer)
    double tanHalf = 0;                      // tan of half the vertical field of view, for perspective
    double orthoHalf = 0;                    // half the view's height when orthographic (0: perspective)
    int width = 0, height = 0;
    bool showEnvironment = false;            // the HDRI seen behind the part; else the background is transparent
    double bgTanHalf = 0;                    // orthographic: the lens the HDRI behind is seen through, as tanHalf
    int maxBounces = 12;
    float envTurn[9] = {1, 0, 0, 0, 1, 0, 0, 0, 1}; // from the world to the environment's own axes, a column at a time
    TraceGround ground;
    bool operator==(const TraceView& o) const;
};

// Compiles the shaders. displayGlsl declares `vec3 display(vec3)` and `vec3 dither(vec3)` (the view transform the
// raster view uses, so both look the same). False, with why, if the driver lacks OpenGL 4.3 compute shaders.
bool traceInit(const std::string& displayGlsl, std::string* why);
bool traceReady();
// The scene: triangles and, per triangle, an index into materials. Restarts the image.
void traceScene(const std::vector<TraceTri>& tris, const std::vector<int>& triMaterial, const std::vector<TraceMaterial>& materials);
// Node materials (shading.h's shaderCode): the GLSL defining nodeMaterial(), compiled into the tracer when it differs
// from the last; empty for none. False, with the compiler's why, if it doesn't compile: the tracer then keeps
// working without nodes. Restarts the image when it changes.
bool traceShaderCode(const std::string& glsl, std::string* why);
// The values the node code reads (prm[]), and the part's units per meter: nodes see positions in the part's own units
// (mm for most), so a texture's scale reads as the user thinks of sizes. Restarts the image when they change.
void traceShaderParams(const std::vector<float>& params, float unitsPerMeter);
// A baked texel's width in the part's units: textures leave out detail finer than about two of them, so the views show
// what a bake at that size keeps, faster. 0 keeps every detail. Restarts the image when it changes. The bake never caps.
void traceNodeTexel(float partUnits);
float traceNodeTexelNow();
// For the raster view's shader to run the same node code: the declarations it needs from the tracer (the node
// values' and images' buffers, the scene's BVH and trace() for Edge Wear, bumpEps and unitScale, basis(),
// fresnelDielectric(), Bsdf; not PI), those buffers bound at their bindings, Bump's step as the tracer sets it, and
// the BVH's node count for the nodeCount uniform (0 with no scene).
std::string traceNodeHost();
void traceBindNodeBuffers();
float traceBumpEps();
int traceNodeCount();
// Image Texture nodes' images, at the indices the node code reads them (ShaderCode.images): RGBA8 a pixel, rows from
// the top. An empty one reads as magenta. Restarts the image.
struct TraceImage { int width = 0, height = 0; std::vector<uint32_t> rgba; };
void traceImages(const std::vector<TraceImage>& images);
// An image file through Windows' decoders (PNG, JPG, TIFF, BMP, GIF...), as RGBA8.
bool readImageRgba(const std::string& path, int& width, int& height, std::vector<uint32_t>& rgba, std::string* why);
// The environment: the texture the view uses (equirectangular, z up, as dirUv maps it) for its light, and the image
// itself for choosing directions toward its bright parts. Restarts the image.
void traceEnvironment(unsigned texture, const std::vector<float>& rgb, int width, int height);
// Adds samples for this view, restarting when the view differs from the last one. Stops adding at maxSamples. frameMs:
// the GPU time it may take, filled with as many samples as fit; one at least, and only one just after a restart.
void traceStep(const TraceView& view, double frameMs, int maxSamples);
// Whether the image is shown and saved denoised (denoise.h). Turning it on restarts an image begun without it. False,
// with why, if its library is missing or it stopped on an error: it's then off.
bool traceDenoise(bool on, std::string* why);
bool traceDenoiseLive(std::string* why);  // whether the view itself can be; elsewhere only saved images are, on the processor
void traceDenoiseOnProcessor(bool on);    // for checks: as on a computer without an NVIDIA card
int traceSamples();
void traceRestart();
// Draws the image in rect (x, y, width, height in the viewport's pixels, from its bottom left), scaled when its size
// differs: the view transform at this exposure, and where it's transparent, a checkerboard, as image editors show it.
// checkerPx: the side of a square, in screen pixels; checkerA/B: its two colors, 0xRRGGBB, as shown (Options > Theme > Background).
// backdrop: what's behind a hidden HDRI instead of the checker: bottom and top colors, or an image filling the frame.
struct TraceBackdrop { unsigned bottom = 0, top = 0, texture = 0; int imageW = 0, imageH = 0; };
void tracePresent(const float rect[4], float exposure, float checkerPx = 12, unsigned checkerA = 0x333333, unsigned checkerB = 0x454545, const TraceBackdrop* backdrop = nullptr);
// The image as a PNG, through the same view transform; where the environment isn't shown, the background is
// transparent, ready to lay over anything.
bool traceSavePng(const std::string& path, float exposure, std::string* why, const TraceBackdrop* backdrop = nullptr);

// For checks: pixels that aren't numbers, the share of the image the part covers, and the part's mean brightness.
bool traceStats(int& badPixels, double& coverage, double& meanLuminance);

// Node materials evaluated at atlas texels (shading.h's bakeTexels), for exports: nodeGlsl and params as shaderCode
// gives them, materials as the tracer takes them (graph indices into that code). Out: 16 floats per texel: base color
// (linear) and 1, metallic and roughness, emission, then the shading normal in the texel's tangent frame (x, y, z).
// Samples are spread over the texel, `footprint` wide on the part, and averaged. False, with why, without compute shaders or if the code fails.
// probeScene false: Edge Wear sees no scene (for points that aren't on the part, as the material preview balls).
bool traceBake(const std::string& nodeGlsl, const std::vector<float>& params, const std::vector<TraceMaterial>& materials, const std::vector<BakeTexel>& texels,
               float unitsPerMeter, int samples, std::vector<float>& out, std::string* why, bool probeScene = true, float footprint = 0);
// An image as a PNG, 4 bytes a pixel (blue, green, red, alpha), rows from the top.
bool writePngBgra(const std::string& path, int width, int height, const std::vector<unsigned char>& bgra, std::string* why);

// The view transform on the CPU, for saving: AgX as the shader's agx(), from linear color to display values 0..1.
void agxDisplay(const float in[3], float exposure, float out[3]);

} // namespace anvil
