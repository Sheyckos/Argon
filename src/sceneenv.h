// The scene's environments (HDRIs) and background images: their folders, loading them without holding the app up, and
// importing. Part of app.cpp, included there where the studio is made. See Design.md, "Scene".

// assets/scene/environment/hdri and .../images, or the exe's copy of them.
std::filesystem::path sceneFolder(bool images) { return iconFolder().parent_path() / "scene" / "environment" / (images ? "images" : "hdri"); }
struct SceneFile { std::string name; long long size = 0, time = 0; };
// The folder's files by name, read again each time so new ones show without restarting.
std::vector<SceneFile> readSceneFiles(bool images) {
    static const std::set<std::string> pictures = {".png", ".jpg", ".jpeg", ".bmp", ".tif", ".tiff"};
    std::vector<SceneFile> out;
    std::error_code ec;
    for (const auto& entry : std::filesystem::directory_iterator(sceneFolder(images), ec)) {
        std::string name, ext;
        try { name = entry.path().filename().string(); ext = entry.path().extension().string(); } catch (const std::exception&) { continue; } // a name this Windows' code page can't write
        for (char& c : ext) c = (char)std::tolower((unsigned char)c);
        if (images ? !pictures.count(ext) : ext != ".hdr") continue;
        std::error_code one;
        out.push_back({name, (long long)entry.file_size(one), (long long)entry.last_write_time(one).time_since_epoch().count()});
    }
    std::sort(out.begin(), out.end(), [](const SceneFile& a, const SceneFile& b) { return _stricmp(a.name.c_str(), b.name.c_str()) < 0; });
    return out;
}
std::vector<std::string> hdriFiles() {
    std::vector<std::string> out;
    for (const SceneFile& f : readSceneFiles(false)) out.push_back(f.name);
    return out;
}

PreviewLight g_previewLight;       // the view's environment, small, for the material preview
std::string g_previewLightName;    // which: a file's name, or kStudioHdri
extern int g_previewFrame;         // set to the frame while something is worked out: the app doesn't go idle meanwhile
bool g_sceneSync = false;          // checks: whatever is chosen is loaded before the next line runs, and there's no ground
bool g_testGround = false;         // unless it's what they look at
std::string g_testSwitch;          // --perftest ... switch=<HDRI>: chosen a second in
const int kMostEnvironment = 8192; // wider HDRIs light the part at this width: a 16K one would take 1.4 GB on the GPU

// An environment ready for the GPU, worked out on any thread.
struct SceneEnvironment {
    std::string name, why; // why: what went wrong; empty when it's fine
    int fileW = 0, fileH = 0;
    std::vector<EnvironmentLevel> levels;
    std::vector<float> reduced; int smallW = 0, smallH = 0; // for picking directions toward its lights, and the material preview
    float exposure = 1;
    double seconds = 0;
};
// Averaged down to w x h, each cell over the pixels it covers.
std::vector<float> shrunkImage(const std::vector<float>& rgb, int fromW, int fromH, int w, int h) {
    std::vector<float> out(size_t(w) * h * 3);
    for (int y = 0; y < h; ++y) {
        const int y0 = int((long long)y * fromH / h), y1 = std::max(y0 + 1, int((long long)(y + 1) * fromH / h));
        for (int x = 0; x < w; ++x) {
            const int x0 = int((long long)x * fromW / w), x1 = std::max(x0 + 1, int((long long)(x + 1) * fromW / w));
            double sum[3] = {0, 0, 0};
            for (int yy = y0; yy < y1; ++yy) for (int xx = x0; xx < x1; ++xx) for (int c = 0; c < 3; ++c) sum[c] += rgb[(size_t(yy) * fromW + xx) * 3 + c];
            for (int c = 0; c < 3; ++c) out[(size_t(y) * w + x) * 3 + c] = float(sum[c] / (double(y1 - y0) * (x1 - x0)));
        }
    }
    return out;
}
// Exposure from its average brightness, so any HDRI lights a part about as brightly. The studio's own values are already
// set for display: its bright lights would raise the mean and darken the room.
float environmentExposure(const std::string& name, const std::vector<float>& rgb) {
    if (name == kStudioHdri) return 1.0f;
    double sum = 0;
    for (size_t i = 0; i + 2 < rgb.size(); i += 3) sum += 0.2126 * rgb[i] + 0.7152 * rgb[i + 1] + 0.0722 * rgb[i + 2];
    return (float)std::clamp(0.45 / std::max(sum / std::max<size_t>(1, rgb.size() / 3), 1e-4), 0.2, 8.0);
}
SceneEnvironment readEnvironment(const std::string& name, const std::string& file, bool quiet, const std::atomic<bool>* stop) {
    SceneEnvironment e;
    e.name = name;
    const auto started = std::chrono::steady_clock::now();
    int w = 2048, h = 1024;
    std::vector<float> rgb;
    if (name == kStudioHdri) { studioEnvironment(w, h, rgb); e.fileW = w; e.fileH = h; }
    else if (!hdrSize(file, e.fileW, e.fileH, &e.why) || !loadHdr(file, w, h, rgb, &e.why, kMostEnvironment, stop)) return e;
    e.exposure = environmentExposure(name, rgb);
    e.smallW = std::min(w, 1024); e.smallH = std::max(1, std::min(h, 512));
    e.reduced = e.smallW == w && e.smallH == h ? rgb : shrunkImage(rgb, w, h, e.smallW, e.smallH);
    e.levels = environmentLevels(std::move(rgb), w, h, quiet);
    e.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count();
    return e;
}
// Lights the view with it, once its texture is whole. remember: it's the user's choice, not a stand-in while theirs loads.
void useEnvironment(const SceneEnvironment& e, unsigned texture, bool remember) {
    if (g_gpu.env) glDeleteTextures(1, &g_gpu.env);
    g_gpu.env = texture;
    g_gpu.envLevels = (int)e.levels.size();
    traceEnvironment(texture, e.reduced, e.smallW, e.smallH); // the Rendered view samples toward its bright parts
    g_gpu.exposure = e.exposure;
    g_previewLight = previewLight(e.reduced, e.smallW, e.smallH, e.exposure);
    g_previewLightName = e.name;
    if (remember) {
        g.studioLight = e.name == kStudioHdri;
        if (!g.studioLight) g.hdri = e.name; // the file is kept while the studio is on, for switching back
    }
    // Any proportions are fine: the image is stretched over the whole sphere either way (a 16:9 Blender render only has
    // taller texels), so there's nothing to warn about.
    logLine("ui", "HDRI " + e.name + ": " + std::to_string(e.fileW) + "x" + std::to_string(e.fileH) + ", used " + std::to_string(e.levels[0].w) + " wide, exposure " +
                      std::to_string(e.exposure) + ", read in " + std::to_string((int)(e.seconds * 1000)) + " ms");
}
void environmentFailed(const SceneEnvironment& e) {
    logLine("error", "HDRI " + e.name + ": " + e.why);
    g.status = "HDRI " + e.name + " didn't load: " + e.why;
}
// Lights the view with this HDRI from the folder, or the built-in studio, before returning. False leaves the current one.
bool gpuLoadHdri(const std::string& name, bool remember = true) {
    const SceneEnvironment e = readEnvironment(name, (sceneFolder(false) / name).string(), false, nullptr);
    if (!e.why.empty()) { environmentFailed(e); return false; }
    EnvironmentUpload up;
    while (!gpuEnvironmentUpload(e.levels, up, size_t(1) << 40)) {}
    if (!up.texture) return false;
    useEnvironment(e, up.texture, remember);
    return true;
}
// The same behind the app's back: read on other threads, then sent to the GPU a little each frame, the last environment
// lighting the part meanwhile. Choosing another one gives this one up.
struct EnvironmentJob {
    std::string wanted;                 // empty: nothing to do
    std::atomic<bool> stop{false};
    std::future<SceneEnvironment> work;
    SceneEnvironment ready;
    EnvironmentUpload up;
    ~EnvironmentJob() { stop = true; }  // the app is closing: the future's end waits for the thread
} g_environmentJob;
void wantHdri(const std::string& name) {
    EnvironmentJob& j = g_environmentJob;
    if (g_sceneSync) { if (gpuLoadHdri(name)) saveAppSettings(); return; }
    if (j.wanted == name) return;
    if (j.work.valid()) j.stop = true;
    if (j.up.texture) glDeleteTextures(1, &j.up.texture);
    j.up = {}; j.ready = {};
    j.wanted = name == g_previewLightName ? std::string() : name;
    if (j.wanted.empty()) { g.studioLight = name == kStudioHdri; if (!g.studioLight) g.hdri = name; saveAppSettings(); }
}
// HDRI mode: the file chosen last, else the first by name.
void wantHdriFile() {
    const std::vector<std::string> files = hdriFiles();
    if (files.empty()) { g.status = "No .hdr file in " + sceneFolder(false).string(); return; }
    wantHdri(std::find(files.begin(), files.end(), g.hdri) != files.end() ? g.hdri : files.front());
}
bool sceneLoading() { return !g_environmentJob.wanted.empty(); }
void environmentPump() {
    EnvironmentJob& j = g_environmentJob;
    if (j.work.valid() && j.work.wait_for(std::chrono::seconds(0)) == std::future_status::ready) {
        SceneEnvironment e = j.work.get();
        if (e.name == j.wanted && !j.stop) {
            if (e.why.empty()) j.ready = std::move(e);
            else {
                environmentFailed(e);
                j.wanted.clear();
                if (!g.studioLight && g_previewLightName == kStudioHdri) g.studioLight = true; // the one chosen last is gone: the stand-in stays
            }
        }
    }
    if (j.wanted.empty()) return;
    g_previewFrame = ImGui::GetFrameCount();
    if (!j.ready.levels.empty()) {
        if (!gpuEnvironmentUpload(j.ready.levels, j.up, 24 << 20)) return; // about a gigabyte a second at 60 frames
        useEnvironment(j.ready, j.up.texture, true);
        j.up = {}; j.ready = {}; j.wanted.clear();
        saveAppSettings();
    } else if (!j.work.valid()) {
        j.stop = false;
        j.work = std::async(std::launch::async, readEnvironment, j.wanted, (sceneFolder(false) / j.wanted).string(), true, &j.stop);
    }
}
// The lighting mode (the built-in studio or an HDRI file) and the HDRI files, as menu items. Picking a file also
// switches to HDRI mode; the file stays ticked in Studio mode, as the one HDRI mode comes back to.
void hdriMenuItems() {
    const std::vector<std::string> files = hdriFiles();
    if (ImGui::MenuItem("Studio (built in)", nullptr, g.studioLight)) wantHdri(kStudioHdri);
    if (ImGui::MenuItem("HDRI file", nullptr, !g.studioLight, !files.empty()) && g.studioLight) wantHdriFile();
    ImGui::Separator();
    ImGui::TextDisabled("HDRI files");
    if (files.empty()) ImGui::TextDisabled("No .hdr files in %s", sceneFolder(false).string().c_str());
    for (const std::string& name : files)
        if (ImGui::MenuItem(std::filesystem::path(name).stem().string().c_str(), nullptr, name == g.hdri)) wantHdri(name);
}

// The image behind the part, decoded on another thread, at most 4096 pixels a side.
struct DecodedPicture { std::string name; std::vector<unsigned char> px; int w = 0, h = 0; bool ok = false; };
DecodedPicture decodeSceneImage(const std::string& name, const std::string& file, unsigned most, bool quiet) {
    DecodedPicture p;
    p.name = name;
    const HRESULT com = CoInitializeEx(nullptr, COINIT_MULTITHREADED); // on the app's own thread it's already on, another way: fine
    if (quiet) SetThreadPriority(GetCurrentThread(), THREAD_PRIORITY_LOWEST);
    p.ok = decodePicture(file, most, p.px, p.w, p.h);
    if (quiet) SetThreadPriority(GetCurrentThread(), THREAD_PRIORITY_NORMAL);
    if (SUCCEEDED(com)) CoUninitialize();
    return p;
}
struct BackgroundImage {
    std::string name, failed; // the one in tex; the last that couldn't be read
    unsigned tex = 0;
    int w = 0, h = 0;
    std::future<DecodedPicture> work;
} g_backgroundImage;
// The image to show behind the part, or null: none chosen, or not there yet (the color or gradient shows meanwhile).
const BackgroundImage* backgroundImage() {
    BackgroundImage& b = g_backgroundImage;
    if (!g.scene.imageOn || g.scene.image.empty()) return nullptr;
    if (b.work.valid() && (g_sceneSync || b.work.wait_for(std::chrono::seconds(0)) == std::future_status::ready)) {
        const DecodedPicture p = b.work.get();
        if (!p.ok) { b.failed = p.name; g.status = "That image can't be read: " + p.name; logLine("error", "background image " + p.name + " can't be read"); }
        else {
            if (b.tex) glDeleteTextures(1, &b.tex);
            b.tex = makePickerTexture(p.w, p.h, reinterpret_cast<const unsigned*>(p.px.data()), false);
            glBindTexture(GL_TEXTURE_2D, b.tex);
            glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, 0x812F); glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, 0x812F);
            if (gl.GenerateMipmap) { gl.GenerateMipmap(GL_TEXTURE_2D); glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_LINEAR_MIPMAP_LINEAR); }
            glBindTexture(GL_TEXTURE_2D, 0);
            b.name = p.name; b.w = p.w; b.h = p.h;
        }
    }
    if (b.name != g.scene.image && b.failed != g.scene.image && !b.work.valid()) {
        b.work = std::async(std::launch::async, decodeSceneImage, g.scene.image, (sceneFolder(true) / g.scene.image).string(), 4096u, false);
        if (g_sceneSync) return backgroundImage();
    }
    if (b.work.valid()) g_previewFrame = ImGui::GetFrameCount();
    return b.name == g.scene.image && b.tex ? &b : nullptr;
}
// Behind everything, filling the view: its middle kept, and its proportions.
bool drawBackgroundImage(int w, int h) {
    const BackgroundImage* b = backgroundImage();
    if (!b) return false;
    const double k = (double(std::max(1, w)) / std::max(1, h)) / (double(b->w) / std::max(1, b->h)), u = std::min(1.0, k) / 2, v = std::min(1.0, 1 / k) / 2;
    glMatrixMode(GL_PROJECTION); glPushMatrix(); glLoadIdentity();
    glMatrixMode(GL_MODELVIEW); glPushMatrix(); glLoadIdentity();
    glDisable(GL_DEPTH_TEST); glDisable(GL_LIGHTING);
    glEnable(GL_TEXTURE_2D);
    glBindTexture(GL_TEXTURE_2D, b->tex);
    glColor3f(1, 1, 1);
    glBegin(GL_QUADS);
    glTexCoord2d(0.5 - u, 0.5 + v); glVertex2f(-1, -1);
    glTexCoord2d(0.5 + u, 0.5 + v); glVertex2f(1, -1);
    glTexCoord2d(0.5 + u, 0.5 - v); glVertex2f(1, 1);
    glTexCoord2d(0.5 - u, 0.5 - v); glVertex2f(-1, 1);
    glEnd();
    glBindTexture(GL_TEXTURE_2D, 0);
    glDisable(GL_TEXTURE_2D);
    glMatrixMode(GL_PROJECTION); glPopMatrix();
    glMatrixMode(GL_MODELVIEW); glPopMatrix();
    return true;
}

// --- Importing: files copied into the app's folders on another thread, then the last one chosen ---
struct SceneImport { bool images = false; std::vector<std::string> names; std::string why; };
std::future<SceneImport> g_sceneImport;
bool sameFile(const std::filesystem::path& a, const std::filesystem::path& b) {
    std::error_code ec;
    if (std::filesystem::file_size(a, ec) != std::filesystem::file_size(b, ec) || ec) return false;
    std::ifstream fa(a, std::ios::binary), fb(b, std::ios::binary);
    std::vector<char> ba(1 << 20), bb(1 << 20);
    while (fa && fb) {
        fa.read(ba.data(), (std::streamsize)ba.size()); fb.read(bb.data(), (std::streamsize)bb.size());
        if (fa.gcount() != fb.gcount() || std::memcmp(ba.data(), bb.data(), (size_t)fa.gcount()) != 0) return false;
    }
    return true;
}
SceneImport copyIntoScene(bool images, std::vector<std::string> files, std::filesystem::path folder) {
    SceneImport r;
    r.images = images;
    std::error_code ec;
    std::filesystem::create_directories(folder, ec);
    for (const std::string& file : files) {
        const std::filesystem::path from(file);
        const std::string shown = from.filename().string();
        int w = 0, h = 0;
        std::string why;
        if (!images && !hdrSize(file, w, h, &why)) { r.why = shown + ": " + why; continue; }
        // Never over another file: one already there with the same content is used, and any other name taken gets a number.
        std::filesystem::path to = folder / from.filename();
        bool there = false;
        for (int n = 2; std::filesystem::exists(to, ec) && !(there = sameFile(from, to)); ++n) to = folder / (from.stem().string() + " " + std::to_string(n) + from.extension().string());
        if (!there) {
            std::filesystem::path part = to;
            part += ".part"; // under another name until it's whole, so the list never shows half a file
            std::error_code copied;
            std::filesystem::copy_file(from, part, std::filesystem::copy_options::overwrite_existing, copied);
            if (!copied) std::filesystem::rename(part, to, copied);
            if (copied) { std::filesystem::remove(part, ec); r.why = shown + ": it couldn't be copied"; continue; }
        }
        r.names.push_back(to.filename().string());
    }
    return r;
}
void importSceneFiles(bool images) {
    if (g_sceneImport.valid()) return;
    static char paths[32768];
    paths[0] = 0;
    OPENFILENAMEA o{};
    o.lStructSize = sizeof(o);
    o.hwndOwner = g.hwnd;
    o.lpstrFilter = images ? "Images\0*.png;*.jpg;*.jpeg;*.bmp;*.tif;*.tiff\0" : "HDRI (Radiance .hdr)\0*.hdr\0";
    o.lpstrFile = paths;
    o.nMaxFile = sizeof paths;
    o.Flags = OFN_FILEMUSTEXIST | OFN_NOCHANGEDIR | OFN_ALLOWMULTISELECT | OFN_EXPLORER;
    if (!GetOpenFileNameA(&o)) return;
    std::vector<std::string> files;
    const std::string first = paths; // one file whole, or the folder and then each name
    for (const char* at = paths + first.size() + 1; *at; at += std::strlen(at) + 1) files.push_back((std::filesystem::path(first) / at).string());
    if (files.empty()) files.push_back(first);
    g.status = files.size() == 1 ? "Importing " + std::filesystem::path(files[0]).filename().string() + "..." : "Importing " + std::to_string(files.size()) + " files...";
    g_sceneImport = std::async(std::launch::async, copyIntoScene, images, files, sceneFolder(images));
}

// Once a frame, before the view is drawn: whatever has been loaded comes in, and changed settings are kept.
void scenePump() {
    environmentPump();
    if (g_sceneImport.valid()) {
        g_previewFrame = ImGui::GetFrameCount();
        if (g_sceneImport.wait_for(std::chrono::seconds(0)) == std::future_status::ready) {
            const SceneImport r = g_sceneImport.get();
            if (!r.names.empty()) {
                if (r.images) { g.scene.image = r.names.back(); g.scene.imageOn = true; g.showEnvironment = false; g_backgroundImage.failed.clear(); }
                else wantHdri(r.names.back());
                g.status = "Imported " + (r.names.size() == 1 ? r.names[0] : std::to_string(r.names.size()) + " files") + (r.why.empty() ? "." : ", but not " + r.why);
            } else g.status = "Not imported: " + r.why;
            logLine("file", g.status);
        }
    }
    static SceneLook kept = g.scene;
    static bool environmentKept = g.showEnvironment;
    if ((!(kept == g.scene) || environmentKept != g.showEnvironment) && !ImGui::IsMouseDown(ImGuiMouseButton_Left)) { kept = g.scene; environmentKept = g.showEnvironment; saveAppSettings(); }
}
