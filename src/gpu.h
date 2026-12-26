// What Argon needs of the GPU beyond OpenGL 1.1, which is all Windows' opengl32 exports: buffers and shaders, loaded
// from the driver once a context is current. Also a reader for Radiance .hdr images, for the environment.
#pragma once
#include <atomic>
#include <cstddef>
#include <string>
#include <vector>

namespace anvil {

struct GlFns {
    void (__stdcall* GenBuffers)(int, unsigned*) = nullptr;
    void (__stdcall* DeleteBuffers)(int, const unsigned*) = nullptr;
    void (__stdcall* BindBuffer)(unsigned, unsigned) = nullptr;
    void (__stdcall* BufferData)(unsigned, std::ptrdiff_t, const void*, unsigned) = nullptr;
    unsigned (__stdcall* CreateShader)(unsigned) = nullptr;
    void (__stdcall* DeleteShader)(unsigned) = nullptr;
    void (__stdcall* ShaderSource)(unsigned, int, const char* const*, const int*) = nullptr;
    void (__stdcall* CompileShader)(unsigned) = nullptr;
    void (__stdcall* GetShaderiv)(unsigned, unsigned, int*) = nullptr;
    void (__stdcall* GetShaderInfoLog)(unsigned, int, int*, char*) = nullptr;
    unsigned (__stdcall* CreateProgram)() = nullptr;
    void (__stdcall* AttachShader)(unsigned, unsigned) = nullptr;
    void (__stdcall* LinkProgram)(unsigned) = nullptr;
    void (__stdcall* GetProgramiv)(unsigned, unsigned, int*) = nullptr;
    void (__stdcall* GetProgramInfoLog)(unsigned, int, int*, char*) = nullptr;
    void (__stdcall* UseProgram)(unsigned) = nullptr;
    void (__stdcall* DeleteProgram)(unsigned) = nullptr;
    int (__stdcall* GetUniformLocation)(unsigned, const char*) = nullptr;
    void (__stdcall* Uniform1i)(int, int) = nullptr;
    void (__stdcall* Uniform1f)(int, float) = nullptr;
    void (__stdcall* Uniform2f)(int, float, float) = nullptr;
    void (__stdcall* Uniform3f)(int, float, float, float) = nullptr;
    void (__stdcall* Uniform4f)(int, float, float, float, float) = nullptr;
    void (__stdcall* UniformMatrix3fv)(int, int, unsigned char, const float*) = nullptr;
    void (__stdcall* UniformMatrix4fv)(int, int, unsigned char, const float*) = nullptr;
    void (__stdcall* ActiveTexture)(unsigned) = nullptr;
    void (__stdcall* ClientActiveTexture)(unsigned) = nullptr;
    void (__stdcall* GenerateMipmap)(unsigned) = nullptr;
    // Framebuffers (OpenGL 3.0), for what's drawn offscreen and kept: optional, null when the driver lacks them.
    void (__stdcall* GenFramebuffers)(int, unsigned*) = nullptr;
    void (__stdcall* BindFramebuffer)(unsigned, unsigned) = nullptr;
    void (__stdcall* FramebufferTexture2D)(unsigned, unsigned, unsigned, unsigned, int) = nullptr;
    void (__stdcall* GenRenderbuffers)(int, unsigned*) = nullptr;
    void (__stdcall* BindRenderbuffer)(unsigned, unsigned) = nullptr;
    void (__stdcall* RenderbufferStorage)(unsigned, unsigned, int, int) = nullptr;
    void (__stdcall* FramebufferRenderbuffer)(unsigned, unsigned, unsigned, unsigned) = nullptr;
    unsigned (__stdcall* CheckFramebufferStatus)(unsigned) = nullptr;
    void (__stdcall* TexImage3D)(unsigned, int, int, int, int, int, int, unsigned, unsigned, const void*) = nullptr;
};
extern GlFns gl;

// Loads the functions above from the current context. False if any is missing.
bool gpuLoad();
bool gpuReady();
bool gpuHasFramebuffers(); // the optional framebuffer functions above all loaded
// A shader program from its two stages' source. 0 with the compiler's message in log when it fails.
unsigned gpuProgram(const char* vertex, const char* fragment, std::string* log);
// Compiled programs kept on disk between runs, by their source and the driver. Stored: 0 when there is none that loads.
// Keepable goes before linking one to store.
unsigned gpuStoredProgram(const std::string& source);
void gpuKeepable(unsigned program);
void gpuStoreProgram(const std::string& source, unsigned program);

// Blender's AgX view exactly, as Blender 5.2's config.ocio builds "AgX" on an sRGB display: linear Rec.709 into
// E-Gamut, log2 over [-12.47393, 12.5260688], Blender's own formation table (assets/lut/AgX_Base_sRGB.cube, 57^3,
// tetrahedral), out as gamma 2.4 (Rec.1886) and encoded as sRGB. Shaders get it through kEnvCommon's `agx`: the
// table as a 3D texture on unit kAgxLutUnit, read with texelFetch, and the matrix as `agxIn`.
constexpr int kAgxLutUnit = 15;
bool agxLutLoad(const std::string& path, std::string* why); // the CPU copy, and the texture once gpuLoad has run
bool agxLutLoaded();
void agxLutUse(unsigned program);                           // sets its agxLut and agxIn; leaves no program in use
void agxView(const float in[3], float out[3]);              // the same transform on the CPU, display values 0..1

// A Radiance .hdr image (RGBE, run-length encoded or flat) as linear RGB floats, top row first.
// mostWidth: a wider one is averaged down to it while it's read. stop: gives up once it's true.
bool loadHdr(const std::string& path, int& width, int& height, std::vector<float>& rgb, std::string* why, int mostWidth = 0, const std::atomic<bool>* stop = nullptr);
bool hdrSize(const std::string& path, int& width, int& height, std::string* why); // from its header alone
// An equirectangular environment's levels as half floats, each blurrier: worked out on any thread (quiet: without
// slowing the app), then sent to the GPU at most so many bytes a call. True once the texture is whole.
struct EnvironmentLevel { int w = 0, h = 0; std::vector<unsigned short> rgb; };
std::vector<EnvironmentLevel> environmentLevels(std::vector<float> rgb, int width, int height, bool quiet);
struct EnvironmentUpload { unsigned texture = 0; size_t level = 0; int row = 0; };
bool gpuEnvironmentUpload(const std::vector<EnvironmentLevel>& levels, EnvironmentUpload& at, size_t mostBytes);

} // namespace anvil
