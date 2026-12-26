// Intel's Open Image Denoise, the denoiser Blender's viewport uses, for the Rendered view. Loaded from bin\denoise the
// first time it's needed, so Argon starts and runs without it. On an NVIDIA card it works straight in the graphics
// memory the path tracer draws in; elsewhere on the processor, seconds a pass, for saved images only.
#pragma once
#include <string>

namespace anvil {

struct DenoiseJob {
    unsigned color = 0, normal = 0, albedo = 0; // RGBA32F textures: the noisy image, the first surface's normal (-1..1) and color (0..1)
    unsigned out = 0;                           // a texture of the same size for the result
    int width = 0, height = 0;
    bool alpha = false;                         // alpha is noisy too (the ground's shade over a hidden background): denoised as well; else kept
    bool best = false;                          // the finest network instead of the fastest
};
bool denoiseLoaded(std::string* why);           // the library is there
bool denoiseLive(std::string* why);             // and runs on the card this view is drawn by
// ms: what the denoising itself took. False, with why, if it failed: `out` is then left as it was.
bool denoiseOnCard(const DenoiseJob& job, double* ms, std::string* why);
bool denoiseOnProcessor(const DenoiseJob& job, std::string* why);

} // namespace anvil
