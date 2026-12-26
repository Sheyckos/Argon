// The Scene panel: the ground, the background, the lighting and what the view shows. Part of app.cpp, included there
// after the Materials tab's cards. See Design.md, "Scene".

// --- Previews: each HDRI on a chrome ball, each image small. Made one at a time behind the app's back, only for those in
// sight, and kept on disk, so a 16K file is read for its preview once ever. ---
const int kThumbW = 160, kThumbH = 160, kImageThumbH = 100, kThumbVersion = 3; // the version goes up when they're drawn otherwise
// What a chrome ball shows: the environment in front of it at its middle, bent round to behind it at its rim.
std::vector<unsigned> chromeBall(const std::vector<float>& rgb, int w, int h, float exposure) {
    const int S = 4;
    std::vector<unsigned> px(size_t(kThumbW) * kThumbH, 0);
    for (int y = 0; y < kThumbH; ++y)
        for (int x = 0; x < kThumbW; ++x) {
            double sum[3] = {0, 0, 0};
            int on = 0;
            for (int s = 0; s < S * S; ++s) {
                const double u = ((x + (s % S + 0.5) / S) / kThumbW * 2 - 1) * 1.02, v = (1 - (y + (s / S + 0.5) / S) / kThumbH * 2) * 1.02, rr = u * u + v * v;
                if (rr >= 1) continue;
                ++on;
                const double nz = std::sqrt(1 - rr), k = 2 * nz; // seen from +x: right is +y, up is +z
                const double d[3] = {k * nz - 1, k * u, k * v};
                const double fx = (std::atan2(d[1], d[0]) / (2 * kPi) + 0.5) * w - 0.5, fy = std::acos(std::clamp(d[2], -1.0, 1.0)) / kPi * h - 0.5;
                const int x0 = (int)std::floor(fx), y0 = (int)std::floor(fy);
                const double tx = fx - x0, ty = fy - y0, shine = 0.9 + 0.1 * std::pow(1 - nz, 5);
                for (int j = 0; j < 2; ++j)
                    for (int i = 0; i < 2; ++i) {
                        const float* p = &rgb[(size_t(std::clamp(y0 + j, 0, h - 1)) * w + ((x0 + i) % w + w) % w) * 3];
                        const double weight = (i ? tx : 1 - tx) * (j ? ty : 1 - ty) * shine;
                        for (int c = 0; c < 3; ++c) sum[c] += weight * p[c];
                    }
            }
            if (!on) continue;
            const float lin[3] = {float(sum[0] / on), float(sum[1] / on), float(sum[2] / on)};
            float shown[3];
            agxDisplay(lin, exposure, shown);
            unsigned& out = px[size_t(y) * kThumbW + x];
            out = unsigned(on * 255 / (S * S)) << 24;
            for (int c = 0; c < 3; ++c) out |= unsigned(std::lround(std::clamp(shown[c], 0.0f, 1.0f) * 255)) << (8 * c);
        }
    return px;
}
// Empty when the file can't be read.
std::vector<unsigned> drawSceneThumb(bool image, std::string name, std::string file, const std::atomic<bool>* stop) {
    std::vector<unsigned> px;
    SetThreadPriority(GetCurrentThread(), THREAD_PRIORITY_LOWEST);
    if (image) {
        const DecodedPicture p = decodeSceneImage(name, file, 512, true);
        if (p.ok) { // its middle, filling the tile
            px.resize(size_t(kThumbW) * kImageThumbH);
            const double k = std::min(double(p.w) / kThumbW, double(p.h) / kImageThumbH);
            for (int y = 0; y < kImageThumbH; ++y)
                for (int x = 0; x < kThumbW; ++x) {
                    double sum[4] = {0, 0, 0, 0};
                    for (int s = 0; s < 9; ++s) {
                        const int sx = std::clamp(int(p.w / 2.0 + (x + (s % 3 + 0.5) / 3 - kThumbW / 2.0) * k), 0, p.w - 1), sy = std::clamp(int(p.h / 2.0 + (y + (s / 3 + 0.5) / 3 - kImageThumbH / 2.0) * k), 0, p.h - 1);
                        for (int c = 0; c < 4; ++c) sum[c] += p.px[(size_t(sy) * p.w + sx) * 4 + c];
                    }
                    unsigned& out = px[size_t(y) * kThumbW + x];
                    for (int c = 0; c < 4; ++c) out |= unsigned(std::lround(sum[c] / 9)) << (8 * c);
                }
        }
    } else {
        int w = 512, h = 256;
        std::vector<float> rgb;
        std::string why;
        if (name == kStudioHdri) studioEnvironment(w, h, rgb);
        else if (!loadHdr(file, w, h, rgb, &why, 512, stop)) rgb.clear();
        if (!rgb.empty()) px = chromeBall(rgb, w, h, environmentExposure(name, rgb));
    }
    SetThreadPriority(GetCurrentThread(), THREAD_PRIORITY_NORMAL);
    return px;
}
struct SceneThumbs {
    std::map<std::string, GLuint> made; // by what it was drawn from; 0: that file can't be read
    std::string working, workingFile;   // the one being drawn, and where it's kept
    std::atomic<bool> stop{false};
    std::future<std::vector<unsigned>> work;
    int readFrame = -1;                 // one is read from disk a frame at most
    ~SceneThumbs() { stop = true; }
} g_sceneThumbs;
bool g_sceneThumbWait = false; // checks: drawn before the frame that shows them ends
enum class ThumbState { Ready, Coming, Broken };
GLuint sceneThumb(bool image, const SceneFile& f, ThumbState& state) {
    SceneThumbs& t = g_sceneThumbs;
    const std::string key = (image ? "image\n" : "hdri\n") + f.name + "\n" + std::to_string(f.size) + "\n" + std::to_string(f.time) + "\n" + std::to_string(kThumbVersion);
    if (const auto it = t.made.find(key); it != t.made.end()) { state = it->second ? ThumbState::Ready : ThumbState::Broken; return it->second; }
    state = ThumbState::Coming;
    const int h = image ? kImageThumbH : kThumbH;
    uint64_t hash = 1469598103934665603ull; // FNV-1a
    for (char c : key) { hash ^= (unsigned char)c; hash *= 1099511628211ull; }
    char name[40];
    std::snprintf(name, sizeof name, "%016llx.%s", (unsigned long long)hash, image ? "image" : "ball");
    const std::string folder = dataPath("scene-previews"), kept = folder.empty() ? std::string() : (std::filesystem::path(folder) / name).string();
    auto use = [&](const std::vector<unsigned>& px) {
        const GLuint tex = makePickerTexture(kThumbW, h, px.data(), false);
        if (gl.GenerateMipmap) { // shown smaller than it's kept
            glBindTexture(GL_TEXTURE_2D, tex);
            gl.GenerateMipmap(GL_TEXTURE_2D);
            glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_LINEAR_MIPMAP_LINEAR);
            glBindTexture(GL_TEXTURE_2D, 0);
        }
        t.made[key] = tex;
        state = ThumbState::Ready;
        return tex;
    };
    const int frame = ImGui::GetFrameCount();
    g_previewFrame = frame; // more to come: the app doesn't go idle
    if (t.working == key) {
        if (!g_sceneThumbWait && t.work.wait_for(std::chrono::seconds(0)) != std::future_status::ready) return 0;
        const std::vector<unsigned> px = t.work.get();
        t.working.clear();
        if (px.empty()) { t.made[key] = 0; state = ThumbState::Broken; return 0; }
        keepPreview(kept, px, 1000);
        return use(px);
    }
    if (t.readFrame != frame || g_sceneThumbWait) {
        std::vector<unsigned> px(size_t(kThumbW) * h);
        if (readPreview(kept, px)) { t.readFrame = frame; return use(px); }
    }
    // One nobody waits for any more (scrolled away) is still finished, and kept: its work isn't lost.
    if (t.work.valid() && t.work.wait_for(std::chrono::seconds(0)) == std::future_status::ready) {
        if (const std::vector<unsigned> px = t.work.get(); !px.empty()) keepPreview(t.workingFile, px, 1000);
        t.working.clear();
    }
    if (!t.work.valid() && !sceneLoading() && agxLutLoaded()) { // the lighting chosen comes first; and the balls need the view's colors
        t.working = key; t.workingFile = kept;
        t.work = std::async(std::launch::async, drawSceneThumb, image, f.name, (sceneFolder(image) / f.name).string(), &t.stop);
        if (g_sceneThumbWait) return sceneThumb(image, f, state);
    }
    return 0;
}
// The files as tiles; the name of the one clicked, or empty. loading: the one on its way.
std::string sceneTiles(const char* id, bool images, const std::string& current, const std::string& loading) {
    static struct { std::vector<SceneFile> files; double at = -10; } lists[2]; // read again every couple of seconds
    auto& list = lists[images];
    if (ImGui::GetTime() - list.at > 2 || g_sceneThumbWait) { list.files = readSceneFiles(images); list.at = ImGui::GetTime(); }
    std::vector<SceneFile> shown = list.files;
    if (!images) shown.insert(shown.begin(), SceneFile{kStudioHdri}); // the built-in one
    std::string picked;
    if (shown.empty()) { ImGui::TextDisabled("No images yet. Import one."); return picked; }
    const float scale = ImGui::GetFrameHeight() / 24, gap = std::round(6 * scale), textH = ImGui::GetTextLineHeight();
    const float wide = ImGui::GetContentRegionAvail().x - ImGui::GetStyle().ScrollbarSize;
    const int across = std::max(1, int((wide + gap) / (std::round(78 * scale) + gap)));
    const float w = std::floor((wide - gap * (across - 1)) / across), pic = images ? std::round(w * kImageThumbH / kThumbW) : w - std::round(12 * scale), tall = pic + textH + std::round(8 * scale);
    const int rows = ((int)shown.size() + across - 1) / across;
    ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, ImVec2(0, 0));
    if (ImGui::BeginChild(id, ImVec2(0, std::min(rows * (tall + gap), std::round((images ? 230 : 300) * scale))))) {
        ImDrawList* dl = ImGui::GetWindowDrawList();
        const ImVec2 from = ImGui::GetCursorScreenPos();
        for (int i = 0; i < (int)shown.size(); ++i) {
            const SceneFile& f = shown[i];
            const ImVec2 a(from.x + (i % across) * (w + gap), from.y + (i / across) * (tall + gap)), b(a.x + w, a.y + tall);
            ImGui::PushID(i);
            ImGui::SetCursorScreenPos(a);
            if (ImGui::InvisibleButton("tile", ImVec2(w, tall))) picked = f.name;
            const bool hovered = ImGui::IsItemHovered(), on = f.name == current;
            ImGui::PopID();
            if (!ImGui::IsRectVisible(a, b)) continue; // not in sight: its preview isn't asked for
            const std::string title = std::filesystem::path(f.name).stem().string();
            ThumbState state;
            const GLuint tex = sceneThumb(images, f, state);
            dl->AddRectFilled(a, b, on ? IM_COL32(0x11, 0x9C, 0xFF, 50) : hovered ? IM_COL32(255, 255, 255, 28) : IM_COL32(0, 0, 0, 50), 4);
            const ImVec2 p(std::round((a.x + b.x - (images ? w : pic)) / 2), a.y + (images ? 0 : std::round(4 * scale))), q(p.x + (images ? w : pic), p.y + pic);
            if (tex) dl->AddImageRounded(ImTextureRef((ImTextureID)(intptr_t)tex), p, q, ImVec2(0, 0), ImVec2(1, 1), IM_COL32_WHITE, images ? 4.0f : 0.0f);
            else if (!images) dl->AddCircleFilled(ImVec2((p.x + q.x) / 2, (p.y + q.y) / 2), pic / 2, IM_COL32(255, 255, 255, 12));
            const char* note = f.name == loading ? "Loading..." : state == ThumbState::Broken ? "Can't be read" : nullptr;
            if (note) {
                const ImVec2 size = ImGui::CalcTextSize(note), at(std::round((a.x + b.x - size.x) / 2), std::round((p.y + q.y - size.y) / 2));
                dl->AddRectFilled(ImVec2(at.x - 4, at.y - 2), ImVec2(at.x + size.x + 4, at.y + size.y + 2), IM_COL32(0, 0, 0, 180), 3);
                dl->AddText(at, IM_COL32_WHITE, note);
            }
            if (on) dl->AddRect(a, b, IM_COL32(0x11, 0x9C, 0xFF, 255), 4, 0, 1.5f);
            const float textW = ImGui::CalcTextSize(title.c_str()).x, room = w - 8;
            const ImVec2 at(textW < room ? std::round((a.x + b.x - textW) / 2) : a.x + 4, b.y - textH - std::round(2 * scale));
            const ImVec4 clip(a.x + 4, a.y, b.x - 4, b.y);
            dl->AddText(ImGui::GetFont(), ImGui::GetFontSize(), at, on || hovered ? IM_COL32_WHITE : IM_COL32(0xC0, 0xC0, 0xC0, 255), title.c_str(), nullptr, 0, &clip);
            if (hovered) {
                if (!f.size) ImGui::SetTooltip("Studio: softboxes in a grey room, built into Argon");
                else {
                    static std::string of, size; // its header alone, read once a tile
                    if (of != f.name) {
                        of = f.name; size.clear();
                        int iw = 0, ih = 0;
                        if (!images && hdrSize((sceneFolder(false) / f.name).string(), iw, ih, nullptr)) size = std::to_string(iw) + " x " + std::to_string(ih) + ", ";
                    }
                    ImGui::SetTooltip("%s\n%s%.1f MB", f.name.c_str(), size.c_str(), f.size / 1048576.0);
                }
            }
        }
        ImGui::SetCursorScreenPos(from);
        ImGui::Dummy(ImVec2(1, rows * (tall + gap) - gap));
    }
    ImGui::EndChild();
    ImGui::PopStyleVar();
    return picked;
}
void sceneImportButtons(bool images) {
    ImGui::PushID(images);
    ImGui::BeginDisabled(g_sceneImport.valid());
    if (ImGui::Button(images ? "Import images..." : "Import HDRIs...")) importSceneFiles(images);
    ImGui::EndDisabled();
    if (ImGui::IsItemHovered()) ImGui::SetTooltip("Copies them into Argon's own folder:\n%s", sceneFolder(images).string().c_str());
    ImGui::SameLine();
    if (ImGui::Button("Open folder")) {
        std::error_code ec;
        std::filesystem::create_directories(sceneFolder(images), ec);
        ShellExecuteA(g.hwnd, "open", sceneFolder(images).string().c_str(), nullptr, nullptr, SW_SHOWNORMAL);
    }
    ImGui::PopID();
}

int sceneBackgroundMode() { return g.showEnvironment ? 3 : g.scene.imageOn ? 2 : g.bgGradient ? 1 : 0; }
void setSceneBackground(int mode) {
    g.showEnvironment = mode == 3;
    g.scene.imageOn = mode == 2;
    if (mode < 2) g.bgGradient = mode == 1;
    if (mode == 2 && g.scene.image.empty()) if (const auto files = readSceneFiles(true); !files.empty()) g.scene.image = files.front().name;
}
void sceneWindow() {
    if (!g.showAppearance || panelHidden("Scene")) return;
    ImGui::SetNextWindowPos(ImVec2(g.viewMax.x - 44, g.viewMin.y + 60), ImGuiCond_FirstUseEver, ImVec2(1, 0));
    ImGui::SetNextWindowSize(ImVec2(310, std::min(720.0f, std::max(200.0f, g.viewMax.y - g.viewMin.y - 90))), ImGuiCond_FirstUseEver);
    noPanelMenu();
    if (beginFloating("Scene", &g.showAppearance, ImGuiWindowFlags_NoCollapse)) {
        SceneLook& s = g.scene;
        const float label = std::round(ImGui::GetFontSize() * 6.2f);
        auto percent = [&](const char* name, double* v, double hi, const char* tip, double lo = 0) {
            numberField(name, v, lo, hi, "%.0f%%", 5, 0.5, FieldParts{true, true, std::max(kMinFieldWidth, ImGui::GetContentRegionAvail().x - label)});
            if (tip && ImGui::IsItemHovered()) ImGui::SetTooltip("%s", tip);
        };
        if (MatCard c("Ground", true); c) {
            tickBox("Show ground", &s.ground);
            ImGui::BeginDisabled(!s.ground);
            ImGui::SetNextItemWidth(-label);
            dropDown("Side", &s.side, kGroundSides, 6);
            if (ImGui::IsItemHovered()) ImGui::SetTooltip("The side of the part the ground is on. It follows the part's size,\nand shows only from the part's side, so it never hides it.");
            percent("Offset", &s.offset, 1000, "How far from the part, in percent of the part's longest side. 0 touches it,\nand less than 0 goes into it.", -100);
            if (const Ground r = groundNow(); r.on && s.offset != 0) ImGui::TextDisabled("%s from the part", lengthText(r.size * s.offset / 100).c_str());
            percent("Floor", &s.floor, 100, "How white the floor itself is. It fades out around the part.");
            tickBox("Reflection", &s.reflect);
            ImGui::BeginDisabled(!s.reflect);
            percent("Strength##reflect", &s.reflectStrength, 100, nullptr);
            percent("Distance", &s.reflectReach, 1000, "How high above the ground the part is still reflected, in percent\nof its longest side. It fades up to there.", 1);
            ImGui::EndDisabled();
            tickBox("Shadow", &s.shadow);
            if (ImGui::IsItemHovered()) ImGui::SetTooltip("The soft shade under the part, where it hides the sky from the ground.");
            ImGui::BeginDisabled(!s.shadow);
            percent("Strength##shadow", &s.shadowStrength, 100, nullptr);
            ImGui::EndDisabled();
            ImGui::EndDisabled();
        }
        if (MatCard c("Background", true); c) {
            int mode = sceneBackgroundMode();
            ImGui::SetNextItemWidth(-1);
            if (dropDown("##background", &mode, "Color\0Gradient\0Image\0Environment (HDRI)\0")) setSceneBackground(mode);
            if (mode == 0) colorField("Color", ColorSlot{"app:background", rgbColor(0x1D1D1D), true});
            if (mode == 1) {
                colorField("Top", ColorSlot{"app:backgroundTop", rgbColor(kBgTopColor), true});
                colorField("Bottom", ColorSlot{"app:background", rgbColor(0x1D1D1D), true});
            }
            if (mode == 2) {
                if (const std::string name = sceneTiles("##images", true, s.image, g_backgroundImage.work.valid() ? s.image : std::string()); !name.empty()) { s.image = name; g_backgroundImage.failed.clear(); }
                sceneImportButtons(true);
            }
            if (mode == 3) ImGui::TextDisabled("The HDRI chosen below.");
        }
        if (MatCard c("Lighting (HDRI)", true); c) {
            if (const std::string name = sceneTiles("##hdris", false, g_previewLightName, g_environmentJob.wanted); !name.empty()) wantHdri(name);
            sceneImportButtons(false);
        }
        if (MatCard c("Display", true); c) {
            static const char* names[] = {"CAD", "Triangles", "Quads", "UV checker"};
            ImGui::SetNextItemWidth(-label);
            dropDown("Faces", &g.display, names, 4);
            if (g.display == 3) { numberField("px per square", &g.checkerPx, 8, 512, "%d", 8, 0.5, FieldParts{true, true, std::max(kMinFieldWidth, ImGui::GetContentRegionAvail().x - label)}); g.checkerPx = std::max(g.checkerPx, 1); }
            {
                int view = (int)g.edgeView;
                ImGui::SetNextItemWidth(-label);
                if (dropDown("Edges", &view, "Wireframe\0Hidden lines (Z)\0Visible edges\0No edges\0")) g.edgeView = (EdgeView)view;
            }
            tickBox("Materials lit by the HDRI", &g.showReflections);
            if (ImGui::IsItemHovered()) ImGui::SetTooltip("Off, the part has plain flat shading.");
            tickBox("Seams", &g.showSeams);
            tickBox("Surface limits in CAD", &g.showSurfaceLimits);
            tickBox("Grid", &g.showGrid);
            { // Overlays, as Blender's Guides: the axes shown at rest, X Y Z side by side; the others show only hovered
                ImGui::TextUnformatted("Axes");
                static const char* axes[3] = {"X", "Y", "Z"};
                for (int k = 0; k < 3; ++k) {
                    ImGui::SameLine();
                    ImGui::PushStyleColor(ImGuiCol_Text, appInk(g.axisColor[k]));
                    if (tickBox(axes[k], &g.axisShown[k])) saveAppSettings();
                    ImGui::PopStyleColor();
                }
            }
            static const char* picks[] = {"Follow the view", "CAD faces, edges, corners", "Mesh edges"};
            ImGui::SetNextItemWidth(-label);
            dropDown("Clicks select", &g.pickMode, picks, 3);
        }
    }
    ImGui::End();
}
