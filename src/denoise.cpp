#include "denoise.h"
#include "gpu.h"
#include <windows.h>
#include <GL/gl.h>
#include <cstdint>
#include <vector>

namespace anvil {
namespace {
// The part of Open Image Denoise 2's C interface used here, and of CUDA's (nvcuda.dll comes with NVIDIA's driver),
// declared by hand: neither needs its SDK to build Argon.
using Handle = void*;
struct Oidn {
    Handle (*NewDevice)(int) = nullptr;
    Handle (*NewCUDADevice)(const int*, const Handle*, int) = nullptr;
    void (*CommitDevice)(Handle) = nullptr;
    void (*ReleaseDevice)(Handle) = nullptr;
    int (*GetDeviceError)(Handle, const char**) = nullptr;
    Handle (*NewSharedBuffer)(Handle, void*, size_t) = nullptr;
    void (*ReleaseBuffer)(Handle) = nullptr;
    Handle (*NewFilter)(Handle, const char*) = nullptr;
    void (*SetFilterImage)(Handle, const char*, Handle, int, size_t, size_t, size_t, size_t, size_t) = nullptr;
    void (*SetFilterBool)(Handle, const char*, bool) = nullptr;
    void (*SetFilterInt)(Handle, const char*, int) = nullptr;
    void (*CommitFilter)(Handle) = nullptr;
    void (*ExecuteFilter)(Handle) = nullptr;
    void (*ReleaseFilter)(Handle) = nullptr;
} on;
const int kOnProcessor = 1, kFloat = 1, kFloat3 = 3, kFast = 4, kHigh = 6;

struct Cuda {
    int (*Init)(unsigned) = nullptr;
    int (*GLGetDevices)(unsigned*, int*, unsigned, int) = nullptr;
    int (*PrimaryCtxRetain)(Handle*, int) = nullptr;
    int (*CtxPush)(Handle) = nullptr;
    int (*CtxPop)(Handle*) = nullptr;
    int (*RegisterBuffer)(Handle*, unsigned, unsigned) = nullptr;
    int (*Unregister)(Handle) = nullptr;
    int (*Map)(unsigned, Handle*, Handle) = nullptr;
    int (*Unmap)(unsigned, Handle*, Handle) = nullptr;
    int (*MappedPointer)(unsigned long long*, size_t*, Handle) = nullptr;
} cu;

template <class F> bool from(HMODULE dll, F& fn, const char* name) {
    fn = reinterpret_cast<F>(GetProcAddress(dll, name));
    return fn != nullptr;
}
bool told(std::string* why, const std::string& text) { if (why) *why = text; return false; }
bool failed(Handle device, std::string* why) {
    const char* message = nullptr;
    const int code = on.GetDeviceError(device, &message);
    if (code) told(why, "the denoiser: " + std::string(message ? message : "error " + std::to_string(code)));
    return code != 0;
}

// Four images one after the other, 4 floats a pixel: color, normal, albedo, result.
const int kPlanes = 4;
Handle makeFilter(Handle device, Handle buffer, int w, int h, bool alpha, int quality) {
    const Handle f = on.NewFilter(device, "RT");
    const size_t W = w, H = h, pixel = 4 * sizeof(float), plane = W * H * pixel, start = alpha ? 3 * sizeof(float) : 0;
    const int kind = alpha ? kFloat : kFloat3;
    on.SetFilterImage(f, "color", buffer, kind, W, H, start, pixel, W * pixel);
    on.SetFilterImage(f, "normal", buffer, kFloat3, W, H, plane, pixel, W * pixel);
    on.SetFilterImage(f, "albedo", buffer, kFloat3, W, H, 2 * plane, pixel, W * pixel);
    on.SetFilterImage(f, "output", buffer, kind, W, H, 3 * plane + start, pixel, W * pixel);
    on.SetFilterBool(f, "hdr", !alpha);
    on.SetFilterInt(f, "quality", quality);
    on.CommitFilter(f);
    return f;
}

struct Card {
    bool tried = false, ready = false;
    std::string why;
    Handle context = nullptr, device = nullptr;
    unsigned glBuffer = 0;
    Handle resource = nullptr;          // that buffer, as CUDA sees it
    int w = 0, h = 0;
    unsigned long long at = 0;          // where it was mapped, which the filters were made for
    Handle buffer = nullptr;
    Handle filters[3] = {nullptr, nullptr, nullptr}; // fast, best, alpha
    void dropFilters() {
        for (Handle& f : filters) if (f) { on.ReleaseFilter(f); f = nullptr; }
        if (buffer) { on.ReleaseBuffer(buffer); buffer = nullptr; }
        at = 0;
    }
} card;
const unsigned kPack = 0x88EB, kUnpack = 0x88EC, kDynamicCopy = 0x88EA;

// The textures into the bound pack buffer or, without one, into memory at `base`. The result starts as the noisy image,
// so its alpha is right when only the color is denoised.
void readPlanes(const DenoiseJob& job, char* base) {
    const size_t plane = size_t(job.width) * job.height * 4 * sizeof(float);
    const unsigned textures[kPlanes] = {job.color, job.normal, job.albedo, job.color};
    int was = 0;
    glGetIntegerv(GL_TEXTURE_BINDING_2D, &was);
    for (int i = 0; i < kPlanes; ++i) { glBindTexture(GL_TEXTURE_2D, textures[i]); glGetTexImage(GL_TEXTURE_2D, 0, GL_RGBA, GL_FLOAT, base + i * plane); }
    glBindTexture(GL_TEXTURE_2D, (unsigned)was);
}
void writeResult(const DenoiseJob& job, const char* from) {
    int was = 0;
    glGetIntegerv(GL_TEXTURE_BINDING_2D, &was);
    glBindTexture(GL_TEXTURE_2D, job.out);
    glTexSubImage2D(GL_TEXTURE_2D, 0, 0, 0, job.width, job.height, GL_RGBA, GL_FLOAT, from);
    glBindTexture(GL_TEXTURE_2D, (unsigned)was);
}
} // namespace

bool denoiseLoaded(std::string* why) {
    static bool tried = false, ok = false;
    if (!tried) {
        tried = true;
        wchar_t path[MAX_PATH] = L"";
        GetModuleFileNameW(nullptr, path, MAX_PATH);
        std::wstring folder = path;
        folder = folder.substr(0, folder.find_last_of(L"\\/") + 1) + L"denoise\\OpenImageDenoise.dll";
        const HMODULE dll = LoadLibraryExW(folder.c_str(), nullptr, LOAD_WITH_ALTERED_SEARCH_PATH); // what it needs, from its own folder
        ok = dll && from(dll, on.NewDevice, "oidnNewDevice") && from(dll, on.NewCUDADevice, "oidnNewCUDADevice") && from(dll, on.CommitDevice, "oidnCommitDevice") &&
             from(dll, on.ReleaseDevice, "oidnReleaseDevice") && from(dll, on.GetDeviceError, "oidnGetDeviceError") && from(dll, on.NewSharedBuffer, "oidnNewSharedBuffer") &&
             from(dll, on.ReleaseBuffer, "oidnReleaseBuffer") && from(dll, on.NewFilter, "oidnNewFilter") && from(dll, on.SetFilterImage, "oidnSetFilterImage") &&
             from(dll, on.SetFilterBool, "oidnSetFilterBool") && from(dll, on.SetFilterInt, "oidnSetFilterInt") && from(dll, on.CommitFilter, "oidnCommitFilter") &&
             from(dll, on.ExecuteFilter, "oidnExecuteFilter") && from(dll, on.ReleaseFilter, "oidnReleaseFilter");
    }
    return ok || told(why, "bin\\denoise, the denoiser's library, is missing or incomplete");
}

bool denoiseLive(std::string* why) {
    if (card.tried) return card.ready || told(why, card.why);
    card.tried = true;
    auto no = [&](const std::string& text) { card.why = text; return told(why, text); };
    std::string text;
    if (!denoiseLoaded(&text)) return no(text);
    const HMODULE dll = LoadLibraryW(L"nvcuda.dll");
    if (!dll || !(from(dll, cu.Init, "cuInit") && from(dll, cu.GLGetDevices, "cuGLGetDevices_v2") && from(dll, cu.PrimaryCtxRetain, "cuDevicePrimaryCtxRetain") &&
                  from(dll, cu.CtxPush, "cuCtxPushCurrent_v2") && from(dll, cu.CtxPop, "cuCtxPopCurrent_v2") && from(dll, cu.RegisterBuffer, "cuGraphicsGLRegisterBuffer") &&
                  from(dll, cu.Unregister, "cuGraphicsUnregisterResource") && from(dll, cu.Map, "cuGraphicsMapResources") && from(dll, cu.Unmap, "cuGraphicsUnmapResources") &&
                  from(dll, cu.MappedPointer, "cuGraphicsResourceGetMappedPointer_v2")))
        return no("denoising the view needs an NVIDIA card");
    unsigned count = 0;
    int device = 0;
    if (cu.Init(0) || cu.GLGetDevices(&count, &device, 1, 1) || !count) return no("the view isn't drawn by an NVIDIA card"); // 1: all devices of this context
    if (cu.PrimaryCtxRetain(&card.context, device)) return no("CUDA didn't start on this card");
    const Handle stream = nullptr; // the default one
    card.device = on.NewCUDADevice(&device, &stream, 1);
    if (!card.device) { failed(nullptr, &text); return no(text.empty() ? "the denoiser doesn't support this card" : text); }
    on.CommitDevice(card.device);
    if (failed(card.device, &text)) return no(text);
    card.ready = true;
    return true;
}

bool denoiseOnCard(const DenoiseJob& job, double* ms, std::string* why) {
    if (!denoiseLive(why)) return false;
    const size_t bytes = size_t(job.width) * job.height * 4 * sizeof(float) * kPlanes;
    struct InContext { // CUDA's context, only while it's used here
        InContext() { cu.CtxPush(card.context); }
        ~InContext() { Handle popped; cu.CtxPop(&popped); }
    } inContext;
    if (!card.resource || card.w != job.width || card.h != job.height) {
        card.dropFilters();
        if (card.resource) { cu.Unregister(card.resource); card.resource = nullptr; }
        if (!card.glBuffer) gl.GenBuffers(1, &card.glBuffer);
        while (glGetError() != GL_NO_ERROR) {}
        gl.BindBuffer(kPack, card.glBuffer);
        gl.BufferData(kPack, std::ptrdiff_t(bytes), nullptr, kDynamicCopy);
        gl.BindBuffer(kPack, 0);
        if (glGetError() != GL_NO_ERROR) return told(why, "not enough graphics memory to denoise an image this large");
        if (cu.RegisterBuffer(&card.resource, card.glBuffer, 0)) { card.resource = nullptr; return told(why, "CUDA couldn't share the image"); }
        card.w = job.width; card.h = job.height;
    }
    gl.BindBuffer(kPack, card.glBuffer);
    readPlanes(job, nullptr);
    gl.BindBuffer(kPack, 0);
    if (cu.Map(1, &card.resource, nullptr)) return told(why, "CUDA couldn't open the image");
    unsigned long long at = 0;
    size_t size = 0;
    bool ok = !cu.MappedPointer(&at, &size, card.resource) && size >= bytes;
    if (!ok) told(why, "CUDA couldn't read the image");
    LARGE_INTEGER t0, t1, freq;
    QueryPerformanceFrequency(&freq);
    if (ok) {
        if (at != card.at) {
            card.dropFilters();
            card.buffer = on.NewSharedBuffer(card.device, reinterpret_cast<void*>(uintptr_t(at)), bytes);
            card.at = at;
        }
        auto ready = [&](int i) { if (!card.filters[i]) card.filters[i] = makeFilter(card.device, card.buffer, card.w, card.h, i == 2, i == 1 ? kHigh : kFast); return card.filters[i]; };
        const Handle color = ready(job.best ? 1 : 0), alpha = job.alpha ? ready(2) : nullptr;
        QueryPerformanceCounter(&t0);
        on.ExecuteFilter(color);
        if (alpha) on.ExecuteFilter(alpha);
        QueryPerformanceCounter(&t1);
        if (ms) *ms = double(t1.QuadPart - t0.QuadPart) * 1000.0 / double(freq.QuadPart);
        ok = !failed(card.device, why);
        if (!ok) card.dropFilters();
    }
    cu.Unmap(1, &card.resource, nullptr);
    if (!ok) return false;
    gl.BindBuffer(kUnpack, card.glBuffer);
    writeResult(job, reinterpret_cast<const char*>(bytes / kPlanes * 3));
    gl.BindBuffer(kUnpack, 0);
    return true;
}

bool denoiseOnProcessor(const DenoiseJob& job, std::string* why) {
    if (!denoiseLoaded(why)) return false;
    const Handle device = on.NewDevice(kOnProcessor);
    if (!device) return failed(nullptr, why) ? false : told(why, "the denoiser doesn't run on this processor");
    on.CommitDevice(device);
    bool ok = !failed(device, why);
    if (ok) {
        std::vector<float> planes(size_t(job.width) * job.height * 4 * kPlanes);
        readPlanes(job, reinterpret_cast<char*>(planes.data()));
        const Handle buffer = on.NewSharedBuffer(device, planes.data(), planes.size() * sizeof(float));
        for (int pass = 0; pass < (job.alpha ? 2 : 1); ++pass) {
            const Handle f = makeFilter(device, buffer, job.width, job.height, pass == 1, pass == 0 && job.best ? kHigh : kFast);
            on.ExecuteFilter(f);
            on.ReleaseFilter(f);
        }
        ok = !failed(device, why);
        on.ReleaseBuffer(buffer);
        if (ok) writeResult(job, reinterpret_cast<const char*>(planes.data() + planes.size() / kPlanes * 3));
    }
    on.ReleaseDevice(device);
    return ok;
}

} // namespace anvil
