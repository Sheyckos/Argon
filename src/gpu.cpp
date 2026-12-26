#include "gpu.h"
#include <windows.h>
#include <GL/gl.h>
#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <cstdint>
#include <vector>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <filesystem>
#include <future>
#include <thread>

namespace anvil {

GlFns gl;
namespace {
bool g_loaded = false, g_framebuffers = false;
const unsigned kCompileStatus = 0x8B81, kLinkStatus = 0x8B82, kInfoLogLength = 0x8B84;
const unsigned kRgb16f = 0x881B, kHalfFloat = 0x140B;

template <class F> bool load(F& fn, const char* name) {
    fn = reinterpret_cast<F>(wglGetProcAddress(name));
    return fn != nullptr;
}
} // namespace

bool gpuLoad() {
    bool ok = true;
    ok &= load(gl.GenBuffers, "glGenBuffers");
    ok &= load(gl.DeleteBuffers, "glDeleteBuffers");
    ok &= load(gl.BindBuffer, "glBindBuffer");
    ok &= load(gl.BufferData, "glBufferData");
    ok &= load(gl.CreateShader, "glCreateShader");
    ok &= load(gl.DeleteShader, "glDeleteShader");
    ok &= load(gl.ShaderSource, "glShaderSource");
    ok &= load(gl.CompileShader, "glCompileShader");
    ok &= load(gl.GetShaderiv, "glGetShaderiv");
    ok &= load(gl.GetShaderInfoLog, "glGetShaderInfoLog");
    ok &= load(gl.CreateProgram, "glCreateProgram");
    ok &= load(gl.AttachShader, "glAttachShader");
    ok &= load(gl.LinkProgram, "glLinkProgram");
    ok &= load(gl.GetProgramiv, "glGetProgramiv");
    ok &= load(gl.GetProgramInfoLog, "glGetProgramInfoLog");
    ok &= load(gl.UseProgram, "glUseProgram");
    ok &= load(gl.DeleteProgram, "glDeleteProgram");
    ok &= load(gl.GetUniformLocation, "glGetUniformLocation");
    ok &= load(gl.Uniform1i, "glUniform1i");
    ok &= load(gl.Uniform1f, "glUniform1f");
    ok &= load(gl.Uniform2f, "glUniform2f");
    ok &= load(gl.Uniform3f, "glUniform3f");
    ok &= load(gl.Uniform4f, "glUniform4f");
    ok &= load(gl.UniformMatrix3fv, "glUniformMatrix3fv");
    ok &= load(gl.UniformMatrix4fv, "glUniformMatrix4fv");
    ok &= load(gl.ActiveTexture, "glActiveTexture");
    ok &= load(gl.ClientActiveTexture, "glClientActiveTexture");
    ok &= load(gl.GenerateMipmap, "glGenerateMipmap");
    ok &= load(gl.TexImage3D, "glTexImage3D");
    bool fb = load(gl.GenFramebuffers, "glGenFramebuffers");
    fb &= load(gl.BindFramebuffer, "glBindFramebuffer");
    fb &= load(gl.FramebufferTexture2D, "glFramebufferTexture2D");
    fb &= load(gl.GenRenderbuffers, "glGenRenderbuffers");
    fb &= load(gl.BindRenderbuffer, "glBindRenderbuffer");
    fb &= load(gl.RenderbufferStorage, "glRenderbufferStorage");
    fb &= load(gl.FramebufferRenderbuffer, "glFramebufferRenderbuffer");
    fb &= load(gl.CheckFramebufferStatus, "glCheckFramebufferStatus");
    g_framebuffers = fb;
    g_loaded = ok;
    return ok;
}
bool gpuReady() { return g_loaded; }
bool gpuHasFramebuffers() { return g_loaded && g_framebuffers; }

// Compiled programs kept on disk, %LOCALAPPDATA%\Argon\shaders\<hash>.bin: node materials' take seconds to compile, and did at
// every start. The hash is of the source and the driver, which alone can read its own; one it refuses is compiled again.
namespace {
void(__stdcall* g_getProgramBinary)(unsigned, int, int*, unsigned*, void*) = nullptr;
void(__stdcall* g_programBinary)(unsigned, unsigned, const void*, int) = nullptr;
void(__stdcall* g_programParameter)(unsigned, unsigned, int) = nullptr;
bool binariesReady() {
    static const bool ok = load(g_getProgramBinary, "glGetProgramBinary") && load(g_programBinary, "glProgramBinary") && load(g_programParameter, "glProgramParameteri");
    return ok;
}
std::filesystem::path programFile(const std::string& source) {
    char base[MAX_PATH] = "";
    if (!GetEnvironmentVariableA("LOCALAPPDATA", base, MAX_PATH)) return {};
    unsigned long long h = 1469598103934665603ull; // FNV-1a
    auto add = [&](const char* s) { for (; s && *s; ++s) { h ^= (unsigned char)*s; h *= 1099511628211ull; } };
    add(source.c_str());
    for (unsigned what : {0x1F00u, 0x1F01u, 0x1F02u}) add(reinterpret_cast<const char*>(glGetString(what))); // vendor, renderer, version
    char name[32];
    std::snprintf(name, sizeof name, "%016llx.bin", h);
    return std::filesystem::path(base) / "Argon" / "shaders" / name;
}
} // namespace
unsigned gpuStoredProgram(const std::string& source) {
    if (!g_loaded || !binariesReady()) return 0;
    const std::filesystem::path file = programFile(source);
    std::ifstream in(file, std::ios::binary | std::ios::ate);
    const std::streamoff size = in ? std::streamoff(in.tellg()) : 0;
    unsigned format = 0;
    if (size <= std::streamoff(sizeof format)) return 0;
    std::vector<char> data(size_t(size) - sizeof format);
    in.seekg(0);
    in.read(reinterpret_cast<char*>(&format), sizeof format);
    if (!in.read(data.data(), std::streamsize(data.size()))) return 0;
    in.close();
    const unsigned p = gl.CreateProgram();
    g_programBinary(p, format, data.data(), int(data.size()));
    int ok = 0;
    gl.GetProgramiv(p, kLinkStatus, &ok);
    std::error_code ec;
    if (!ok) { gl.DeleteProgram(p); while (glGetError() != GL_NO_ERROR) {} std::filesystem::remove(file, ec); return 0; }
    std::filesystem::last_write_time(file, std::filesystem::file_time_type::clock::now(), ec); // used again: the last to go
    return p;
}
void gpuKeepable(unsigned program) { if (binariesReady()) g_programParameter(program, 0x8257, 1); } // PROGRAM_BINARY_RETRIEVABLE_HINT
void gpuStoreProgram(const std::string& source, unsigned program) {
    if (!binariesReady()) return;
    int length = 0;
    gl.GetProgramiv(program, 0x8741, &length); // PROGRAM_BINARY_LENGTH
    const std::filesystem::path file = programFile(source);
    if (length <= 0 || file.empty()) return;
    std::vector<char> data(size_t(length), 0);
    unsigned format = 0;
    int got = 0;
    g_getProgramBinary(program, length, &got, &format, data.data());
    if (got <= 0) return;
    std::error_code ec;
    std::filesystem::create_directories(file.parent_path(), ec);
    {
        std::ofstream out(file, std::ios::binary);
        out.write(reinterpret_cast<const char*>(&format), sizeof format);
        out.write(data.data(), got);
    }
    // Every edit of a graph's shape makes another: past 150 files, the ones longest unused go.
    std::vector<std::pair<std::filesystem::file_time_type, std::filesystem::path>> kept;
    for (const auto& e : std::filesystem::directory_iterator(file.parent_path(), ec)) if (e.path().extension() == ".bin") kept.push_back({e.last_write_time(ec), e.path()});
    std::sort(kept.begin(), kept.end());
    for (size_t i = 0; i + 150 < kept.size(); ++i) std::filesystem::remove(kept[i].second, ec);
}

unsigned gpuProgram(const char* vertex, const char* fragment, std::string* log) {
    if (!g_loaded) { if (log) *log = "the driver lacks shader support"; return 0; }
    const std::string source = std::string(vertex) + "\n//---\n" + fragment;
    if (const unsigned stored = gpuStoredProgram(source)) return stored;
    auto stage = [&](unsigned type, const char* src) -> unsigned {
        const unsigned s = gl.CreateShader(type);
        gl.ShaderSource(s, 1, &src, nullptr);
        gl.CompileShader(s);
        int ok = 0;
        gl.GetShaderiv(s, kCompileStatus, &ok);
        if (!ok) {
            char buf[4096] = "";
            gl.GetShaderInfoLog(s, sizeof(buf), nullptr, buf);
            if (log) *log += buf[0] ? std::string(buf) : std::string(type == 0x8B31 ? "the vertex stage failed, with no message from the driver" : "the fragment stage failed, with no message from the driver");
            gl.DeleteShader(s);
            return 0;
        }
        return s;
    };
    const unsigned vs = stage(0x8B31, vertex), fs = stage(0x8B30, fragment);
    if (!vs || !fs) return 0;
    const unsigned p = gl.CreateProgram();
    gl.AttachShader(p, vs);
    gl.AttachShader(p, fs);
    gpuKeepable(p);
    gl.LinkProgram(p);
    int ok = 0;
    gl.GetProgramiv(p, kLinkStatus, &ok);
    gl.DeleteShader(vs);
    gl.DeleteShader(fs);
    if (!ok) {
        char buf[4096] = "";
        gl.GetProgramInfoLog(p, sizeof(buf), nullptr, buf);
        if (log) *log += buf[0] ? std::string(buf) : std::string("linking failed, with no message from the driver");
        return 0;
    }
    gpuStoreProgram(source, p);
    return p;
}

// Runs fn(y0, y1) over the rows 0..h in slices on several threads: the environment's loading and blurring are
// per-row work, and done on one thread they held up the first frame for seconds.
// quiet: behind the app's back, on half as many threads that give way to everything else.
template <class F> void parallelRows(int h, F fn, bool quiet = false) {
    const int all = std::clamp(int(std::thread::hardware_concurrency()), 1, 16), parts = quiet ? std::max(1, all / 2) : all;
    if (h < 64 || parts == 1) { fn(0, h); return; }
    std::vector<std::future<void>> work;
    for (int i = 0; i < parts; ++i) work.push_back(std::async(std::launch::async, [&fn, quiet](int y0, int y1) {
        if (quiet) SetThreadPriority(GetCurrentThread(), THREAD_PRIORITY_LOWEST);
        fn(y0, y1);
        if (quiet) SetThreadPriority(GetCurrentThread(), THREAD_PRIORITY_NORMAL); // the thread goes back to a pool
    }, int((long long)h * i / parts), int((long long)h * (i + 1) / parts)));
    for (auto& f : work) f.get();
}

namespace {
// A file as memory, read from disk only where it's looked at: a 16K HDRI is 370 MB, too much to copy whole for a small picture.
struct MappedFile {
    HANDLE file = INVALID_HANDLE_VALUE, map = nullptr;
    const unsigned char* data = nullptr;
    size_t size = 0;
    explicit MappedFile(const std::string& path) {
        file = CreateFileA(path.c_str(), GENERIC_READ, FILE_SHARE_READ, nullptr, OPEN_EXISTING, FILE_FLAG_SEQUENTIAL_SCAN, nullptr);
        LARGE_INTEGER n{};
        if (file == INVALID_HANDLE_VALUE || !GetFileSizeEx(file, &n) || n.QuadPart <= 0) return;
        map = CreateFileMappingA(file, nullptr, PAGE_READONLY, 0, 0, nullptr);
        if (map) data = static_cast<const unsigned char*>(MapViewOfFile(map, FILE_MAP_READ, 0, 0, 0));
        if (data) size = size_t(n.QuadPart);
    }
    ~MappedFile() {
        if (data) UnmapViewOfFile(data);
        if (map) CloseHandle(map);
        if (file != INVALID_HANDLE_VALUE) CloseHandle(file);
    }
    MappedFile(const MappedFile&) = delete;
    MappedFile& operator=(const MappedFile&) = delete;
};
// The header: the image's size, and `at` moved to its first row. Null when it's fine, else what's wrong.
const char* hdrHeader(const unsigned char*& at, const unsigned char* end, int& width, int& height) {
    auto line = [&](std::string& out) {
        if (at >= end) return false;
        const unsigned char* nl = std::find(at, end, (unsigned char)'\n');
        out.assign((const char*)at, (const char*)nl);
        at = nl < end ? nl + 1 : end;
        return true;
    };
    std::string text;
    if (end - at < 2 || at[0] != '#' || at[1] != '?' || !line(text)) return "not a Radiance .hdr file";
    bool rgbe = false;
    while (line(text) && !text.empty()) if (text.find("FORMAT=32-bit_rle_rgbe") == 0) rgbe = true;
    if (!rgbe) return "only RGBE .hdr files are read";
    if (!line(text)) return "no image size";
    char ya[3] = "", xa[3] = "";
    if (std::sscanf(text.c_str(), "%2s %d %2s %d", ya, &height, xa, &width) != 4 || std::strcmp(ya, "-Y") || std::strcmp(xa, "+X") || width <= 0 || height <= 0)
        return "only the usual -Y +X orientation is read";
    return nullptr;
}
} // namespace

bool hdrSize(const std::string& path, int& width, int& height, std::string* why) {
    const MappedFile file(path);
    if (!file.data) { if (why) *why = "can't open the file"; return false; }
    const unsigned char* at = file.data;
    const char* wrong = hdrHeader(at, file.data + file.size, width, height);
    if (wrong && why) *why = wrong;
    return !wrong;
}

bool loadHdr(const std::string& path, int& width, int& height, std::vector<float>& rgb, std::string* why, int mostWidth, const std::atomic<bool>* stop) {
    auto fail = [&](const char* text) { if (why) *why = text; return false; };
    const MappedFile file(path);
    if (!file.data) return fail("can't open the file");
    const unsigned char *at = file.data, *end = file.data + file.size;
    int fullW = 0, fullH = 0;
    if (const char* wrong = hdrHeader(at, end, fullW, fullH)) return fail(wrong);
    // Wider than asked: averaged in blocks as the rows are read, so the whole image is never in memory. What's left
    // past the last whole block goes into it.
    const int step = mostWidth > 0 ? (fullW + mostWidth - 1) / mostWidth : 1;
    width = std::max(1, fullW / step); height = std::max(1, fullH / step);
    float scales[256] = {};
    for (int e = 1; e < 256; ++e) scales[e] = std::ldexp(1.0f, e - 136);
    std::vector<unsigned char> scan(size_t(fullW) * 4);
    rgb.assign(size_t(width) * height * 3, 0.0f);
    for (int y = 0; y < fullH; ++y) {
        if (stop && (y & 15) == 0 && *stop) return fail("stopped");
        if (end - at < 4) return fail("the image ends early");
        const unsigned char* head = at;
        at += 4;
        if (fullW >= 8 && fullW < 32768 && head[0] == 2 && head[1] == 2 && ((head[2] << 8) | head[3]) == fullW) {
            // New run-length encoding: each of the four channels in turn, as runs or literal spans.
            for (int c = 0; c < 4; ++c)
                for (int x = 0; x < fullW;) {
                    if (at >= end) return fail("the image ends early");
                    int count = *at++;
                    if (count > 128) {
                        count -= 128;
                        if (at >= end || x + count > fullW) return fail("a bad run");
                        const unsigned char value = *at++;
                        for (int k = 0; k < count; ++k) scan[size_t(x++) * 4 + c] = value;
                    } else {
                        if (count == 0 || x + count > fullW) return fail("a bad span");
                        if (end - at < count) return fail("the image ends early");
                        for (int k = 0; k < count; ++k) scan[size_t(x++) * 4 + c] = *at++;
                    }
                }
        } else { // flat pixels: this one was already read
            if (end - head < std::ptrdiff_t(fullW) * 4) return fail("the image ends early");
            std::memcpy(scan.data(), head, size_t(fullW) * 4);
            at = head + size_t(fullW) * 4;
        }
        const int row = std::min(height - 1, y / step);
        float* line = &rgb[size_t(row) * width * 3];
        for (int x = 0, col = 0, in = 0; x < fullW; ++x) {
            const unsigned char* p = &scan[size_t(x) * 4];
            const float scale = scales[p[3]];
            float* out = line + col * 3;
            out[0] += p[0] * scale; out[1] += p[1] * scale; out[2] += p[2] * scale;
            if (++in == step && col < width - 1) { in = 0; ++col; }
        }
        if (step > 1 && (y == fullH - 1 || std::min(height - 1, (y + 1) / step) != row)) { // the row's blocks are full
            const int rows = y - row * step + 1;
            for (int x = 0; x < width; ++x) {
                const float n = float(rows) * float(x == width - 1 ? fullW - (width - 1) * step : step);
                for (int c = 0; c < 3; ++c) line[x * 3 + c] /= n;
            }
        }
    }
    return true;
}

namespace {
unsigned short halfFloat(float f) {
    f = std::min(f, 65504.0f); // a sun can be brighter than a half float holds
    uint32_t b;
    std::memcpy(&b, &f, 4);
    const uint32_t sign = (b >> 16) & 0x8000u;
    b &= 0x7FFFFFFFu;
    if (b < 0x33000001u) return (unsigned short)sign;
    if (b < 0x38800000u) { // too small for a full exponent
        const int shift = 126 - int(b >> 23);
        const uint32_t m = (b & 0x7FFFFFu) | 0x800000u, r = m >> shift, left = m & ((1u << shift) - 1), mid = 1u << (shift - 1);
        return (unsigned short)(sign | (r + (left > mid || (left == mid && (r & 1)) ? 1 : 0)));
    }
    const uint32_t r = (b - 0x38000000u) >> 13, left = b & 0x1FFFu;
    return (unsigned short)(sign | (r + (left > 0x1000u || (left == 0x1000u && (r & 1)) ? 1 : 0)));
}
} // namespace
std::vector<EnvironmentLevel> environmentLevels(std::vector<float> rgb, int width, int height, bool quiet) {
    std::vector<EnvironmentLevel> out;
    if (rgb.empty()) return out;
    auto keep = [&](const std::vector<float>& img, int w, int h) {
        out.push_back({w, h, std::vector<unsigned short>(img.size())});
        std::vector<unsigned short>& to = out.back().rgb;
        parallelRows(h, [&](int y0, int y1) { for (size_t i = size_t(y0) * w * 3; i < size_t(y1) * w * 3; ++i) to[i] = halfFloat(img[i]); }, quiet);
    };
    // The top and bottom rows are each one point of the sphere, straight up and straight down, stretched across the
    // image. Each is made its own average: a direction there has no angle round the horizon to speak of, so any
    // difference along those rows showed as a face pointing straight up flickering while the view turned.
    auto poles = [](std::vector<float>& img, int w, int h) {
        for (int y : {0, h - 1}) {
            double mean[3] = {0, 0, 0};
            for (int x = 0; x < w; ++x) for (int c = 0; c < 3; ++c) mean[c] += img[(size_t(y) * w + x) * 3 + c];
            for (int x = 0; x < w; ++x) for (int c = 0; c < 3; ++c) img[(size_t(y) * w + x) * 3 + c] = float(mean[c] / w);
        }
    };
    std::vector<float> prev = std::move(rgb), half, tmp;
    poles(prev, width, height);
    keep(prev, width, height);
    // The blurrier levels rough surfaces reflect. Plain mipmaps average 2x2 blocks, which magnified look blocky rather
    // than blurred, so each level is the last one halved and then given a Gaussian blur of about one of its texels.
    // Across a row it widens toward the poles, where the image stretches the sphere, and it wraps round the horizon.
    int pw = width, ph = height;
    while (pw > 1 || ph > 1) {
        const int w = std::max(1, pw / 2), h = std::max(1, ph / 2);
        half.assign(size_t(w) * h * 3, 0.0f);
        parallelRows(h, [&](int y0, int y1) {
        for (int y = y0; y < y1; ++y)
            for (int x = 0; x < w; ++x)
                for (int c = 0; c < 3; ++c) {
                    float sum = 0;
                    int n = 0;
                    for (int dy = 0; dy < 2; ++dy)
                        for (int dx = 0; dx < 2; ++dx) {
                            const int sx = std::min(pw - 1, x * 2 + dx), sy = std::min(ph - 1, y * 2 + dy);
                            sum += prev[(size_t(sy) * pw + sx) * 3 + c];
                            ++n;
                        }
                    half[(size_t(y) * w + x) * 3 + c] = sum / n;
                }
        }, quiet);
        const float sigma = 1.0f;
        tmp.assign(half.size(), 0.0f);
        parallelRows(h, [&](int y0, int y1) {
        for (int y = y0; y < y1; ++y) { // across, wrapping, wider toward the poles
            const double lat = 3.14159265358979 * ((y + 0.5) / h - 0.5);
            const float sx = std::min(sigma / (float)std::max(std::cos(lat), 1e-3), w / 6.0f + sigma);
            const int taps = 24; // spread over three sigma each way, however wide that is
            const float step = std::max(1.0f, 3 * sx / taps);
            std::vector<int> offs;
            std::vector<float> weights;
            float wsum = 0;
            for (int k = -taps; k <= taps; ++k) {
                const float off = k * step;
                if (std::abs(off) > 3 * sx + 0.5f) continue;
                offs.push_back((int)std::lround(off));
                weights.push_back(std::exp(-0.5f * off * off / (sx * sx)));
                wsum += weights.back();
            }
            for (float& g : weights) g /= wsum;
            const float* row = &half[size_t(y) * w * 3];
            for (int x = 0; x < w; ++x) {
                float acc[3] = {0, 0, 0};
                for (size_t k = 0; k < offs.size(); ++k) {
                    int at = (x + offs[k]) % w;
                    if (at < 0) at += w;
                    for (int c = 0; c < 3; ++c) acc[c] += weights[k] * row[at * 3 + c];
                }
                for (int c = 0; c < 3; ++c) tmp[(size_t(y) * w + x) * 3 + c] = acc[c];
            }
        }
        }, quiet);
        float down[7], downSum = 0;
        for (int k = -3; k <= 3; ++k) downSum += down[k + 3] = std::exp(-0.5f * k * k / (sigma * sigma));
        parallelRows(h, [&](int y0, int y1) {
        for (int y = y0; y < y1; ++y) // down, held at the poles
            for (int x = 0; x < w; ++x) {
                float acc[3] = {0, 0, 0};
                for (int k = -3; k <= 3; ++k) {
                    const int at = std::clamp(y + k, 0, h - 1);
                    for (int c = 0; c < 3; ++c) acc[c] += down[k + 3] * tmp[(size_t(at) * w + x) * 3 + c];
                }
                for (int c = 0; c < 3; ++c) half[(size_t(y) * w + x) * 3 + c] = acc[c] / downSum;
            }
        }, quiet);
        poles(half, w, h);
        keep(half, w, h);
        prev.swap(half);
        pw = w; ph = h;
    }
    return out;
}

bool gpuEnvironmentUpload(const std::vector<EnvironmentLevel>& levels, EnvironmentUpload& at, size_t mostBytes) {
    if (!g_loaded || levels.empty()) return true;
    if (!at.texture) {
        glGenTextures(1, &at.texture);
        glBindTexture(GL_TEXTURE_2D, at.texture);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, GL_REPEAT); // round the horizon
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, 0x812F);    // GL_CLAMP_TO_EDGE at the poles
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_LINEAR_MIPMAP_LINEAR);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_LINEAR);
        // Anisotropic filtering: a polished rim reflects a long thin strip of the image per read (the part shader's
        // textureGrad), blurred along it only. Every GL 3+ desktop driver has it (EXT/ARB_texture_filter_anisotropic).
        glTexParameterf(GL_TEXTURE_2D, 0x84FE, 16.0f); // GL_TEXTURE_MAX_ANISOTROPY
    }
    glBindTexture(GL_TEXTURE_2D, at.texture);
    glPixelStorei(GL_UNPACK_ALIGNMENT, 1);
    size_t left = mostBytes;
    while (at.level < levels.size() && left > 0) {
        const EnvironmentLevel& l = levels[at.level];
        const size_t rowBytes = size_t(l.w) * 6;
        if (at.row == 0) glTexImage2D(GL_TEXTURE_2D, int(at.level), kRgb16f, l.w, l.h, 0, GL_RGB, kHalfFloat, nullptr);
        const int rows = int(std::clamp<size_t>(left / rowBytes, 1, size_t(l.h - at.row)));
        glTexSubImage2D(GL_TEXTURE_2D, int(at.level), 0, at.row, l.w, rows, GL_RGB, kHalfFloat, &l.rgb[size_t(at.row) * l.w * 3]);
        left -= std::min(left, rows * rowBytes);
        at.row += rows;
        if (at.row == l.h) { at.row = 0; ++at.level; }
    }
    glPixelStorei(GL_UNPACK_ALIGNMENT, 4);
    glBindTexture(GL_TEXTURE_2D, 0);
    return at.level == levels.size();
}

namespace {
struct AgxLut { int n = 0; std::vector<float> rgb; unsigned tex = 0; double in[3][3] = {}; } g_agx;
const double kAgxMinEv = -12.47393, kAgxMaxEv = 12.5260688117;

// Linear Rec.709 to linear E-Gamut, from the two matrices Blender's config gives: XYZ to Rec.709 (inverted here) and
// XYZ to E-Gamut. Row-major.
void agxInMatrix(double out[3][3]) {
    const double to709[3][3] = {{3.2409699, -1.5373832, -0.4986108}, {-0.9692436, 1.8759675, 0.0415551}, {0.0556301, -0.2039770, 1.0569715}};
    const double toEGamut[3][3] = {{1.5250528, -0.3159135, -0.1226583}, {-0.5091526, 1.3333274, 0.1382844}, {0.0957153, 0.0508974, 0.7879558}};
    const double (&m)[3][3] = to709;
    const double det = m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0]) +
                       m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
    double inv[3][3];
    for (int r = 0; r < 3; ++r)
        for (int c = 0; c < 3; ++c) {
            const int r1 = (c + 1) % 3, r2 = (c + 2) % 3, c1 = (r + 1) % 3, c2 = (r + 2) % 3;
            inv[r][c] = (m[r1][c1] * m[r2][c2] - m[r1][c2] * m[r2][c1]) / det; // adjugate: cofactor of (c, r)
        }
    for (int r = 0; r < 3; ++r)
        for (int c = 0; c < 3; ++c) out[r][c] = toEGamut[r][0] * inv[0][c] + toEGamut[r][1] * inv[1][c] + toEGamut[r][2] * inv[2][c];
}
} // namespace

bool agxLutLoad(const std::string& path, std::string* why) {
    std::ifstream in(path);
    if (!in) { if (why) *why = "can't open " + path; return false; }
    // .cube: keyword lines, then N^3 rows of "r g b" with red changing fastest, then green, then blue.
    int n = 0;
    std::vector<float> rgb;
    std::string line;
    while (std::getline(in, line)) {
        if (line.empty() || line[0] == '#') continue;
        if (line.rfind("LUT_3D_SIZE", 0) == 0) { n = std::atoi(line.c_str() + 11); rgb.reserve(size_t(n) * n * n * 3); continue; }
        if (!std::isdigit((unsigned char)line[0]) && line[0] != '-' && line[0] != '.') continue; // TITLE, DOMAIN_...
        float r, g, b;
        if (std::sscanf(line.c_str(), "%f %f %f", &r, &g, &b) == 3) { rgb.push_back(r); rgb.push_back(g); rgb.push_back(b); }
    }
    if (n < 2 || rgb.size() != size_t(n) * n * n * 3) {
        if (why) *why = path + ": expected a 3D table, got size " + std::to_string(n) + " with " + std::to_string(rgb.size() / 3) + " entries";
        return false;
    }
    g_agx.n = n; g_agx.rgb = std::move(rgb);
    agxInMatrix(g_agx.in);
    if (g_loaded && gl.TexImage3D) {
        const unsigned kTex3d = 0x806F, kRgb32f = 0x8815, kWrapR = 0x8072;
        if (!g_agx.tex) glGenTextures(1, &g_agx.tex);
        gl.ActiveTexture(0x84C0 + kAgxLutUnit);
        glBindTexture(kTex3d, g_agx.tex);
        glTexParameteri(kTex3d, GL_TEXTURE_MIN_FILTER, GL_NEAREST); // read with texelFetch, interpolated by hand
        glTexParameteri(kTex3d, GL_TEXTURE_MAG_FILTER, GL_NEAREST);
        glTexParameteri(kTex3d, GL_TEXTURE_WRAP_S, 0x812F); glTexParameteri(kTex3d, GL_TEXTURE_WRAP_T, 0x812F); glTexParameteri(kTex3d, kWrapR, 0x812F);
        glPixelStorei(GL_UNPACK_ALIGNMENT, 4);
        gl.TexImage3D(kTex3d, 0, (int)kRgb32f, n, n, n, 0, GL_RGB, GL_FLOAT, g_agx.rgb.data());
        gl.ActiveTexture(0x84C0); // the table stays bound on its own unit; nothing else binds a 3D texture there
    }
    return true;
}

bool agxLutLoaded() { return g_agx.n > 0; }

void agxLutUse(unsigned program) {
    if (!program || !g_loaded) return;
    gl.UseProgram(program);
    gl.Uniform1i(gl.GetUniformLocation(program, "agxLut"), kAgxLutUnit);
    float m[9];
    for (int r = 0; r < 3; ++r)
        for (int c = 0; c < 3; ++c) m[r * 3 + c] = (float)g_agx.in[r][c];
    gl.UniformMatrix3fv(gl.GetUniformLocation(program, "agxIn"), 1, 1 /* row-major */, m);
    gl.UseProgram(0);
}

void agxView(const float in[3], float out[3]) {
    if (!g_agx.n) { for (int i = 0; i < 3; ++i) out[i] = 0.0f; return; }
    const int n = g_agx.n;
    double p[3];
    for (int i = 0; i < 3; ++i) {
        const double e = g_agx.in[i][0] * in[0] + g_agx.in[i][1] * in[1] + g_agx.in[i][2] * in[2];
        const double v = std::clamp((std::log2(std::max(e, 1e-10)) - kAgxMinEv) / (kAgxMaxEv - kAgxMinEv), 0.0, 1.0);
        p[i] = v * (n - 1);
    }
    // Tetrahedral interpolation, as OCIO does for this table.
    int b[3]; double f[3];
    for (int i = 0; i < 3; ++i) { b[i] = std::min((int)std::floor(p[i]), n - 2); f[i] = p[i] - b[i]; }
    auto at = [&](int dr, int dg, int db, int ch) {
        return (double)g_agx.rgb[(size_t((b[0] + dr) + n * ((b[1] + dg) + n * (b[2] + db)))) * 3 + ch];
    };
    const double fr = f[0], fg = f[1], fb = f[2];
    for (int ch = 0; ch < 3; ++ch) {
        const double c000 = at(0, 0, 0, ch), c111 = at(1, 1, 1, ch);
        double d;
        if (fr > fg) {
            if (fg > fb)      d = (1 - fr) * c000 + (fr - fg) * at(1, 0, 0, ch) + (fg - fb) * at(1, 1, 0, ch) + fb * c111;
            else if (fr > fb) d = (1 - fr) * c000 + (fr - fb) * at(1, 0, 0, ch) + (fb - fg) * at(1, 0, 1, ch) + fg * c111;
            else              d = (1 - fb) * c000 + (fb - fr) * at(0, 0, 1, ch) + (fr - fg) * at(1, 0, 1, ch) + fg * c111;
        } else {
            if (fb > fg)      d = (1 - fb) * c000 + (fb - fg) * at(0, 0, 1, ch) + (fg - fr) * at(0, 1, 1, ch) + fr * c111;
            else if (fb > fr) d = (1 - fg) * c000 + (fg - fb) * at(0, 1, 0, ch) + (fb - fr) * at(0, 1, 1, ch) + fr * c111;
            else              d = (1 - fg) * c000 + (fg - fr) * at(0, 1, 0, ch) + (fr - fb) * at(1, 1, 0, ch) + fb * c111;
        }
        const double lin = std::clamp(std::pow(std::max(d, 0.0), 2.4), 0.0, 1.0); // Rec.1886 out
        out[ch] = (float)(lin <= 0.0031308 ? lin * 12.92 : 1.055 * std::pow(lin, 1.0 / 2.4) - 0.055); // sRGB encoding
    }
}

} // namespace anvil
