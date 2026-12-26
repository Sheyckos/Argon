// Issue reports: the window the user tells a problem in, and what brings its view and inputs back. Part of app.cpp, which
// includes it once, after the panels and dialogs it uses. See Design.md, "Issue reports"; read them with tools/reports.ps1.
//
// %LOCALAPPDATA%\Argon\reports\<id>\ is one report, and reports\draft the one being written:
//   report.txt     title, times, file, follow-up, then the description
//   log.txt        the end of the session's log when it was sent
//   start\         the scene as it was when the report was begun
//   capture-<n>\   a scene each, with box.txt and box.png: the part of it the user drew a box around, and what's in it
//   recording-<n>\ the scene it began in, input.txt (what the mouse and keyboard did) and end\, the scene it ended in
// A scene: part.anv, state.txt (reportState), layout.ini, settings.txt, picture.png, and window-<n>.png for each panel
// floating out of the main window.
#pragma once

bool g_reportTest = false; // Argon.exe --reporttest
const char* const kReportTitle = "Report an issue";

struct ReportDraft {
    bool open = false, loaded = false;
    char title[256] = "", text[16384] = "";
    bool followUp = false;
    std::string follow, created, part; // the report it follows (an id), when it was begun and on which file
    bool merged = false;               // the window is drawn inside the main one, so it hides while a picture is taken
    enum What { Start, Capture, RecordStart, RecordEnd };
    struct Wanted { What what; std::string folder; int frame; };
    std::vector<Wanted> wanted;        // scenes to save once the frame is drawn
    std::map<std::string, ImVec2> at;  // its buttons' middles, in view coordinates, for the test
    int kind = 0;                      // kReportKinds
    std::string boxing;                // the capture whose box is being drawn (reportBoxOverlay); empty when none is
    ImGuiID boxIn = 0;                 // the viewport the drag began in, and where; 0 before it
    ImVec2 boxFrom{0, 0};
} g_report;
const char* const kReportKinds[] = {"not said", "Interface", "Feature"};
std::map<ImGuiID, int> g_reportFloats; // the last scene's floating windows: viewport -> the n of its window-<n>.png
struct ReportEntry { std::string id, title; };
std::vector<ReportEntry> g_reportEntries; // the sent ones, newest first

std::string reportsFolder() { return dataPath("reports"); }
std::string reportDraftFolder() { return (std::filesystem::path(reportsFolder()) / "draft").string(); }
std::string reportTime(const char* format) {
    const std::time_t now = std::time(nullptr);
    char text[64] = "";
    std::strftime(text, sizeof text, format, std::localtime(&now));
    return text;
}
std::string reportRead(const std::filesystem::path& path) {
    std::ifstream in(path, std::ios::binary);
    return std::string((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
}
bool reportWrite(const std::filesystem::path& path, const std::string& text) {
    std::ofstream out(path, std::ios::binary);
    out << text;
    return bool(out.flush());
}
std::vector<std::string> reportLines(const std::string& text) {
    std::vector<std::string> lines;
    std::stringstream in(text);
    for (std::string line; std::getline(in, line);) { if (!line.empty() && line.back() == '\r') line.pop_back(); lines.push_back(line); }
    return lines;
}
// report.txt: "key: value" lines, then the description after "description:".
std::map<std::string, std::string> reportFields(const std::filesystem::path& folder) {
    std::map<std::string, std::string> fields;
    const std::string text = reportRead(folder / "report.txt");
    const std::string mark = "\ndescription:\n";
    const size_t at = text.find(mark);
    if (at != std::string::npos) fields["description"] = text.substr(at + mark.size());
    for (const std::string& line : reportLines(text.substr(0, at)))
        if (const size_t colon = line.find(": "); colon != std::string::npos) fields[line.substr(0, colon)] = line.substr(colon + 2);
    return fields;
}
void reportSaveDraft(const std::string& sent = {}) {
    std::string text = "title: " + std::string(g_report.title) + "\nabout: " + kReportKinds[g_report.kind] + "\ncreated: " + g_report.created + "\n";
    if (!sent.empty()) text += "sent: " + sent + "\n";
    text += "file: " + g_report.part + "\nbuild: " __DATE__ " " __TIME__ "\n";
    if (g_report.followUp && !g_report.follow.empty()) text += "follow-up of: " + g_report.follow + "\n";
    text += "\ndescription:\n" + std::string(g_report.text);
    std::error_code ec;
    std::filesystem::create_directories(reportDraftFolder(), ec);
    if (!reportWrite(std::filesystem::path(reportDraftFolder()) / "report.txt", text)) g.status = "The report couldn't be written to " + reportDraftFolder();
}
void reportListEntries() {
    g_reportEntries.clear();
    std::error_code ec;
    for (const auto& e : std::filesystem::directory_iterator(reportsFolder(), ec)) {
        const std::string id = e.path().filename().string();
        if (id != "draft" && std::filesystem::exists(e.path() / "report.txt", ec)) g_reportEntries.push_back({id, reportFields(e.path())["title"]});
    }
    std::sort(g_reportEntries.begin(), g_reportEntries.end(), [](const ReportEntry& a, const ReportEntry& b) { return a.id > b.id; });
}
// The draft's captures or recordings, by folder name.
std::vector<std::string> reportScenes(const std::string& kind) {
    std::vector<std::pair<int, std::string>> found;
    std::error_code ec;
    for (const auto& e : std::filesystem::directory_iterator(reportDraftFolder(), ec)) {
        const std::string name = e.path().filename().string();
        if (name.rfind(kind + "-", 0) == 0) found.push_back({std::atoi(name.c_str() + kind.size() + 1), name});
    }
    std::sort(found.begin(), found.end());
    std::vector<std::string> names;
    for (const auto& [n, name] : found) names.push_back(name);
    return names;
}

// --- The view's state: everything on screen that isn't in the part or the settings ---
std::vector<std::pair<const char*, bool*>> reportSwitches() {
    return {{"solids", &g.showSolids}, {"surfaces", &g.showSurfaces}, {"planes", &g.showPlanes}, {"base planes", &g.showBasePlanes}, {"user planes", &g.showUserPlanes},
            {"sketches", &g.showSketches}, {"origin", &g.showOrigin}, {"grid", &g.showGrid}, {"sketch grid", &g.showSketchGrid}, {"temporary axes", &g.showTempAxes},
            {"dimensions", &g.showDims}, {"annotations", &g.showAnnotations}, {"relations", &g.showRelations}, {"seams", &g.showSeams}, {"surface limits", &g.showSurfaceLimits},
            {"orthographic", &g.ortho}, {"rendered", &g.rendered}, {"reflections", &g.showReflections}, {"studio light", &g.studioLight}, {"environment", &g.showEnvironment},
            {"transparent render", &g.renderTransparent}, {"denoised render", &g.renderDenoise}, {"camera marks", &g.showCameraMarks}, {"cross field", &g.showField}, {"layout v4", &g.layoutV4}, {"field layout", &g.layoutField},
            {"edit preview", &g.showEditPreview}, {"partial preview", &g.previewPartial}, {"later features", &g.previewFollowing}, {"sketch's feature", &g.showSketchFeature},
            {"construction mode", &g.constructionMode}, {"view selector", &g.viewCube}, {"full view", &g.viewFull}, {"full shading", &g.shadeFull}, {"messages hidden", &g_hideMessages},
            {"uv window", &g.showUv}, {"variables window", &g.showVariables}, {"cameras window", &g.showCameras}, {"status window", &g.showStatus},
            {"appearance window", &g.showAppearance}, {"shading window", &g.showShading}, {"options window", &g_showOptions}, {"customize window", &g_showCustomize}};
}
std::vector<std::pair<const char*, std::string*>> reportTexts() {
    return {{"ribbon tab", &g.commandTab}, {"face", &g.selectedRoot}, {"flat face", &g.pickedFace}, {"feature", &g.selectedFeature}, {"sketch", &g.selectedSketch},
            {"axis", &g.selectedAxis}, {"material", &g.matSel}, {"shading material", &g_shadeMaterial}};
}
std::string reportCam() {
    const OrbitCamera& c = g.cam;
    std::string out;
    char n[40];
    for (const double* v : {c.right, c.up, c.back, c.target}) for (int k = 0; k < 3; ++k) { std::snprintf(n, sizeof n, "%.9g,", v[k]); out += n; }
    std::snprintf(n, sizeof n, "%.9g", c.dist);
    return out + n;
}
bool reportSetCam(const std::string& text) {
    double v[13];
    std::stringstream in(text);
    std::string part;
    for (double& x : v) { if (!std::getline(in, part, ',')) return false; x = std::atof(part.c_str()); }
    for (int k = 0; k < 3; ++k) { g.cam.right[k] = v[k]; g.cam.up[k] = v[3 + k]; g.cam.back[k] = v[6 + k]; g.cam.target[k] = v[9 + k]; }
    g.cam.dist = v[12];
    return true;
}
// "key=value" lines; a key comes several times when there are several of it.
std::string reportState() {
    std::string out;
    auto put = [&](const std::string& key, const std::string& value) { out += key + "=" + value + "\n"; };
    auto each = [&](const char* key, const auto& list) { for (const std::string& v : list) put(key, v); };
    put("window", std::to_string(g.winW) + "," + std::to_string(g.winH));
    put("cam", reportCam());
    put("through camera", g_camView.on ? "1" : "0");
    for (const auto& [name, on] : reportSwitches()) put(name, *on ? "1" : "0");
    put("display", std::to_string(g.display));
    put("edges", std::to_string((int)g.edgeView));
    put("preview style", std::to_string((int)g.previewStyle));
    put("clicks select", std::to_string(g.pickMode));
    put("options page", std::to_string(g_optionsPage));
    each("shown alone", g_isolate); // Shift+H; what H hid is in the part, as hiddenroot and hiddenplane
    if (g_section.on) {
        put("section panel", g_sectionPanel ? "1" : "0");
        for (int i = 0; i < 3; ++i) {
            const SectionPlane& p = g_section.planes[i];
            char v[160];
            std::snprintf(v, sizeof v, "%d,%d,%d,%d,%.9g,%.9g,%.9g,", i, p.on, p.face, p.flip, p.offset, p.tiltX, p.tiltY);
            put("section", v + p.key);
        }
    }
    each("open sketch", g.openSketches);
    if (!g.activeSketch.empty()) {
        put("editing sketch", g.activeSketch);
        put("tool", std::to_string((int)g.tool));
        for (int id : g.skSel) put("sketch item", std::to_string(id));
        for (int id : g.dimSel) put("sketch dimension", std::to_string(id));
    }
    if (!g.editing.empty()) put("editing feature", g.editing);
    for (const auto& [name, text] : reportTexts()) if (!text->empty()) put(name, *text);
    each("more faces", g.moreFaces);
    each("edge", g.selectedEdges);
    each("lit feature", g.litFeatures);
    each("lit body", g.litBody);
    if (g.selectedPlane >= 0) put("plane", planeKey(g.selectedPlane));
    each("tree open", g.treeOpen);
    for (const char* tab : {kTreeTab, kSettingsTab, kMaterialsTab}) // the side panels in front; the layout file alone doesn't settle it
        if (const ImGuiWindow* w = ImGui::FindWindowByName(tab); w && w->DockNode && w->DockNode->SelectedTabId == w->TabId) put("panel in front", tab);
    return out;
}
// The other way, on the part it was taken with. The camera comes last: opening a sketch moves it.
void reportApplyState(const std::string& text) {
    std::map<std::string, std::vector<std::string>> all;
    for (const std::string& line : reportLines(text)) if (const size_t eq = line.find('='); eq != std::string::npos) all[line.substr(0, eq)].push_back(line.substr(eq + 1));
    auto one = [&](const char* key) { const auto it = all.find(key); return it == all.end() ? std::string() : it->second[0]; };
    auto number = [&](const char* key, int otherwise) { const std::string v = one(key); return v.empty() ? otherwise : std::atoi(v.c_str()); };
    if (!all["editing sketch"].empty()) {
        if (all["open sketch"].size() > 1) enterSketches(all["open sketch"], one("editing sketch")); else enterSketch(one("editing sketch"));
        g.tool = (Tool)number("tool", 0);
        for (const std::string& id : all["sketch item"]) g.skSel.push_back(std::atoi(id.c_str()));
        for (const std::string& id : all["sketch dimension"]) g.dimSel.push_back(std::atoi(id.c_str()));
    }
    if (!one("editing feature").empty()) beginEdit(one("editing feature"));
    if (one("through camera") == "1") lookThroughCamera(true);
    for (const auto& [name, on] : reportSwitches()) if (!all[name].empty()) *on = one(name) == "1";
    g.display = number("display", g.display);
    g.edgeView = (EdgeView)number("edges", (int)g.edgeView);
    g.previewStyle = (PreviewStyle)number("preview style", (int)g.previewStyle);
    g.pickMode = number("clicks select", g.pickMode);
    g_optionsPage = number("options page", g_optionsPage);
    g_isolate = std::set<std::string>(all["shown alone"].begin(), all["shown alone"].end());
    if (!all["section"].empty()) {
        g_section.on = g_section.chosen = true;
        g_sectionPanel = one("section panel") == "1";
        for (const std::string& line : all["section"]) {
            int i = 0, on = 0, face = 0, flip = 0, used = 0;
            double v[3] = {0, 0, 0};
            if (std::sscanf(line.c_str(), "%d,%d,%d,%d,%lf,%lf,%lf,%n", &i, &on, &face, &flip, &v[0], &v[1], &v[2], &used) != 7 || !used || i < 0 || i > 2) continue;
            SectionPlane& p = g_section.planes[i];
            p.on = on; p.face = face; p.flip = flip; p.offset = v[0]; p.tiltX = v[1]; p.tiltY = v[2]; p.key = line.substr(used);
        }
    }
    for (const auto& [name, value] : reportTexts()) *value = one(name);
    g.moreFaces = all["more faces"];
    g.selectedEdges = all["edge"];
    g.litFeatures = all["lit feature"];
    g.litBody = std::set<std::string>(all["lit body"].begin(), all["lit body"].end());
    g.selectedPlane = -1;
    for (int p = 0; p < planeCount(); ++p) if (!all["plane"].empty() && planeKey(p) == one("plane")) g.selectedPlane = p;
    g.treeOpen = std::set<std::string>(all["tree open"].begin(), all["tree open"].end());
    for (const std::string& tab : all["panel in front"])
        if (ImGuiWindow* w = ImGui::FindWindowByName(tab.c_str()); w && w->DockNode) {
            w->DockNode->SelectedTabId = w->TabId;
            if (w->DockNode->TabBar) w->DockNode->TabBar->NextSelectedTabId = w->TabId;
            ImGui::FocusWindow(w); // ImGui shows the tab of the window last focused
        }
    g.focusTab = nullptr; // or opening a sketch or feature brings its own panel to the front
    reportSetCam(one("cam"));
    g.cadDirty = true;
    ++g.drawStamp;
}

// --- Saving a scene ---
std::vector<unsigned char> reportPixels(int w, int h) { // the frame just drawn, rows from the top
    std::vector<unsigned char> up(size_t(w) * h * 4), px(up.size());
    glPixelStorei(GL_PACK_ALIGNMENT, 1);
    glReadPixels(0, 0, w, h, GL_BGRA_EXT, GL_UNSIGNED_BYTE, up.data());
    for (int y = 0; y < h; ++y) std::copy_n(&up[size_t(h - 1 - y) * w * 4], size_t(w) * 4, &px[size_t(y) * w * 4]);
    for (size_t i = 3; i < px.size(); i += 4) px[i] = 255;
    return px;
}
ImGuiWindow* reportWindowNow() { return ImGui::FindWindowByName(kReportTitle); }
bool reportOwns(const ImGuiWindow* w) { return (w && !std::strncmp(w->Name, "##reportbox", 11)) || (w && reportWindowNow() && w->RootWindowPopupTree == reportWindowNow()); } // its lists too
// Panels in windows of their own, as Windows shows them: each window's own picture, so nothing of other programs.
void reportFloatingWindows(const std::filesystem::path& folder) {
    int n = 0;
    g_reportFloats.clear();
    for (const ImGuiViewport* v : ImGui::GetPlatformIO().Viewports) {
        const HWND hwnd = (HWND)v->PlatformHandleRaw;
        if (v == ImGui::GetMainViewport() || !hwnd || !IsWindowVisible(hwnd) || reportOwns(((const ImGuiViewportP*)v)->Window)) continue;
        RECT r;
        if (!GetWindowRect(hwnd, &r) || r.right - r.left < 40 || r.bottom - r.top < 24) continue;
        const int w = r.right - r.left, h = r.bottom - r.top;
        BITMAPINFO info{};
        info.bmiHeader.biSize = sizeof(info.bmiHeader); info.bmiHeader.biWidth = w; info.bmiHeader.biHeight = -h; info.bmiHeader.biPlanes = 1; info.bmiHeader.biBitCount = 32;
        void* bits = nullptr;
        HDC dc = CreateCompatibleDC(nullptr);
        HBITMAP image = CreateDIBSection(dc, &info, DIB_RGB_COLORS, &bits, nullptr, 0);
        if (image) {
            HGDIOBJ old = SelectObject(dc, image);
            if (PrintWindow(hwnd, dc, 2 /* PW_RENDERFULLCONTENT: what OpenGL drew too */)) {
                GdiFlush();
                std::vector<unsigned char> px((unsigned char*)bits, (unsigned char*)bits + size_t(w) * h * 4);
                for (size_t i = 3; i < px.size(); i += 4) px[i] = 255;
                writePngBgra((folder / ("window-" + std::to_string(++n) + ".png")).string(), w, h, px, nullptr);
                g_reportFloats[v->ID] = n;
            }
            SelectObject(dc, old);
            DeleteObject(image);
        }
        DeleteDC(dc);
    }
}
bool reportSaveScene(const std::filesystem::path& folder, int w, int h) {
    std::error_code ec;
    std::filesystem::create_directories(folder, ec);
    const ImVec2 m = viewMouse(), o = viewOrigin();
    std::string state = "folder=" + g.part.folder + "\n" + reportState();
    if (!reportOwns(GImGui->HoveredWindow) && ImGui::IsMousePosValid() && m.x >= 0 && m.y >= 0 && m.x < w && m.y < h) state += "mouse=" + std::to_string((int)m.x) + "," + std::to_string((int)m.y) + "\n";
    state += "view=" + std::to_string((int)(g.viewMin.x - o.x)) + "," + std::to_string((int)(g.viewMin.y - o.y)) + "," + std::to_string((int)(g.viewMax.x - o.x)) + "," + std::to_string((int)(g.viewMax.y - o.y)) + "\n";
    const bool ok = reportWrite(folder / "part.anv", serializeProject(g.part)) && reportWrite(folder / "state.txt", state) && reportWrite(folder / "layout.ini", ImGui::SaveIniSettingsToMemory());
    std::filesystem::copy_file(dataPath("settings.txt"), folder / "settings.txt", std::filesystem::copy_options::overwrite_existing, ec); // none yet: the usual ones
    std::string why;
    if (!writePngBgra((folder / "picture.png").string(), w, h, reportPixels(w, h), &why) || !ok) { g.status = "The report couldn't be written: " + (why.empty() ? folder.string() : why); return false; }
    reportFloatingWindows(folder);
    return true;
}

// --- The box on a capture ---
// The picture is taken first; then the user drags a box around the problem, over the view or any panel, so where to look
// needs no zooming in. box.txt has the box in the picture's pixels, and what's inside: windows and tabs, tree rows, quick
// toolbar buttons, and the faces seen there.
bool reportCrop(const std::string& picture, const std::string& out, const int box[4]) {
    int w = 0, h = 0;
    std::vector<uint32_t> px;
    if (!readImageRgba(picture, w, h, px, nullptr)) return false;
    const int x0 = std::clamp(box[0], 0, w), y0 = std::clamp(box[1], 0, h), x1 = std::clamp(box[2], 0, w), y1 = std::clamp(box[3], 0, h);
    if (x1 <= x0 || y1 <= y0) return false;
    std::vector<unsigned char> cut;
    for (int y = y0; y < y1; ++y)
        for (int x = x0; x < x1; ++x) { const uint32_t c = px[size_t(y) * w + x]; for (int k : {16, 8, 0}) cut.push_back((unsigned char)(c >> k)); cut.push_back(255); }
    return writePngBgra(out, x1 - x0, y1 - y0, cut, nullptr);
}
void reportSaveBox(const ImGuiViewport* v, ImVec2 lo, ImVec2 hi) { // lo and hi in ImGui's coordinates
    const std::filesystem::path folder = g_report.boxing;
    const bool main = v == ImGui::GetMainViewport();
    const std::string picture = main ? "picture.png" : "window-" + std::to_string(g_reportFloats[v->ID]) + ".png";
    const int box[4] = {(int)(lo.x - v->Pos.x), (int)(lo.y - v->Pos.y), (int)(hi.x - v->Pos.x), (int)(hi.y - v->Pos.y)};
    std::string text = "picture=" + picture + "\nbox=";
    for (int k = 0; k < 4; ++k) text += (k ? "," : "") + std::to_string(box[k]);
    text += "\n";
    const ImRect area(lo, hi);
    for (const ImGuiWindow* w : GImGui->Windows) {
        if (!w->Active || w->Hidden || w->Viewport != v || w->RootWindow != w || reportOwns(w) || (w->Flags & ImGuiWindowFlags_DockNodeHost) || !w->Rect().Overlaps(area)) continue;
        const std::string id = w->Name, name = id.substr(id.find("###") == std::string::npos ? 0 : id.find("###") + 3);
        if (name.rfind("WindowOverViewport", 0) != 0 && name.rfind("Debug##", 0) != 0 && name.rfind("##sidehandle", 0) != 0) text += "window=" + name + "\n";
    }
    if (main) {
        auto inside = [&](ImVec2 p) { return p.x >= box[0] && p.x < box[2] && p.y >= box[1] && p.y < box[3]; };
        for (const auto& [key, at] : g_quickAt) if (inside(at)) text += "button=" + key + "\n";
        for (const auto& [key, at] : g.treeRowAt) if (at.y >= box[1] && at.y < box[3] && box[0] < g.viewMin.x - viewOrigin().x) text += "tree row=" + key + "\n";
        std::set<std::string> faces; // looked for on a grid over the box, where it's over the view
        const ImVec2 a(std::max(lo.x, g.viewMin.x) - viewOrigin().x, std::max(lo.y, g.viewMin.y) - viewOrigin().y), b(std::min(hi.x, g.viewMax.x) - viewOrigin().x, std::min(hi.y, g.viewMax.y) - viewOrigin().y);
        for (int i = 0; b.x > a.x && b.y > a.y && i < 144; ++i) {
            const int f = pickFace(a.x + (b.x - a.x) * (i % 12 + 0.5) / 12, a.y + (b.y - a.y) * (i / 12 + 0.5) / 12);
            if (f >= 0 && f < (int)g.build.faces.size()) faces.insert(g.build.faces[f].id);
        }
        for (const std::string& f : faces) text += "face=" + f + "\n";
    }
    if (!reportWrite(folder / "box.txt", text) || !reportCrop((folder / picture).string(), (folder / "box.png").string(), box)) g.status = "The box couldn't be saved.";
    else g.status = "Capture added, with its box.";
}
bool reportBoxing() { return !g_report.boxing.empty(); }
void reportBoxOverlay() {
    if (!reportBoxing()) return;
    if (ImGui::IsKeyPressed(ImGuiKey_Escape, false)) { g_report.boxing.clear(); g_report.boxIn = 0; return; } // the capture stays, without a box
    const ImGuiIO& io = ImGui::GetIO();
    std::vector<const ImGuiViewport*> over; // Begin may add to ImGui's own list
    for (const ImGuiViewport* v : ImGui::GetPlatformIO().Viewports) if (v == ImGui::GetMainViewport() || g_reportFloats.count(v->ID)) over.push_back(v);
    for (const ImGuiViewport* v : over) {
        ImGui::SetNextWindowViewport(v->ID);
        ImGui::SetNextWindowPos(v->Pos);
        ImGui::SetNextWindowSize(v->Size);
        ImGui::PushStyleVar(ImGuiStyleVar_WindowPadding, ImVec2(0, 0));
        ImGui::PushStyleVar(ImGuiStyleVar_WindowBorderSize, 0);
        ImGui::Begin(("##reportbox" + std::to_string(v->ID)).c_str(), nullptr, ImGuiWindowFlags_NoDecoration | ImGuiWindowFlags_NoMove | ImGuiWindowFlags_NoSavedSettings | ImGuiWindowFlags_NoDocking | ImGuiWindowFlags_NoBackground);
        ImGui::PopStyleVar(2);
        ImGui::BringWindowToDisplayFront(ImGui::GetCurrentWindow());
        ImGui::InvisibleButton("##drag", v->Size);
        ImDrawList* dl = ImGui::GetWindowDrawList();
        const ImVec2 end(v->Pos.x + v->Size.x, v->Pos.y + v->Size.y);
        auto within = [&](ImVec2 p) { return ImVec2(std::clamp(p.x, v->Pos.x, end.x), std::clamp(p.y, v->Pos.y, end.y)); };
        if (ImGui::IsItemActivated()) { g_report.boxIn = v->ID; g_report.boxFrom = io.MousePos; }
        const bool here = g_report.boxIn == v->ID;
        const ImVec2 at = within(io.MousePos), lo(std::min(at.x, g_report.boxFrom.x), std::min(at.y, g_report.boxFrom.y)), hi(std::max(at.x, g_report.boxFrom.x), std::max(at.y, g_report.boxFrom.y));
        const ImU32 dim = IM_COL32(0, 0, 0, 90), line = IM_COL32(0x1A, 0x87, 0xF4, 255);
        if (here) { // everything but the box is dimmed
            dl->AddRectFilled(v->Pos, ImVec2(end.x, lo.y), dim); dl->AddRectFilled(ImVec2(v->Pos.x, hi.y), end, dim);
            dl->AddRectFilled(ImVec2(v->Pos.x, lo.y), ImVec2(lo.x, hi.y), dim); dl->AddRectFilled(ImVec2(hi.x, lo.y), ImVec2(end.x, hi.y), dim);
            dl->AddRect(lo, hi, line, 0.0f, 2.0f);
        } else {
            dl->AddRectFilled(v->Pos, end, dim);
            if (ImGui::IsItemHovered()) { dl->AddLine(ImVec2(at.x, v->Pos.y), ImVec2(at.x, end.y), line); dl->AddLine(ImVec2(v->Pos.x, at.y), ImVec2(end.x, at.y), line); }
        }
        if (v == ImGui::GetMainViewport() && !g_report.boxIn) {
            const char* hint = "Drag a box around the problem, in the view or on any panel. Esc: no box, the whole window.";
            const ImVec2 size = ImGui::CalcTextSize(hint), p(std::floor(v->Pos.x + (v->Size.x - size.x) / 2), std::floor(v->Pos.y + v->Size.y * 0.3f));
            dl->AddRectFilled(ImVec2(p.x - 12, p.y - 8), ImVec2(p.x + size.x + 12, p.y + size.y + 8), IM_COL32(0x25, 0x26, 0x27, 255), 4);
            dl->AddText(p, IM_COL32_WHITE, hint);
        }
        if (ImGui::IsItemDeactivated() && here) {
            g_report.boxIn = 0;
            if (hi.x - lo.x >= 4 && hi.y - lo.y >= 4) { reportSaveBox(v, lo, hi); g_report.boxing.clear(); } // a click alone: try again
        }
        ImGui::End();
    }
}

// --- Recording inputs ---
// What ImGui got, frame by frame, so only what went to Argon's own windows; nothing of what's done in the report's
// window. A line is "<frame> <seconds>" then what changed: m=x,y (m=off), b=<buttons>, w=<wheel>, mods=, +Key, -Key,
// c=<characters>, cam=, size=. F9 is left out: it's the reports' own key.
struct ReportRecorder {
    FILE* file = nullptr;
    std::string folder;
    int frame = 0, buttons = 0, mods = 0, rawButtons = 0, w = 0, h = 0;
    double time = 0;
    ImVec2 at{-1, -1};
    bool away = true, ownPress = false;
    std::set<int> keys;
    std::string cam;
} g_recorder;
int reportButtons() { int b = 0; for (int i = 0; i < 5; ++i) if (ImGui::GetIO().MouseDown[i]) b |= 1 << i; return b; }
bool reportRecording() { return g_recorder.file != nullptr; }
void reportRecordBegin(const std::string& folder) {
    g_recorder = {};
    g_recorder.file = std::fopen((std::filesystem::path(folder) / "input.txt").string().c_str(), "wb");
    if (!g_recorder.file) { g.status = "The recording couldn't be written to " + folder; return; }
    g_recorder.folder = folder;
    g_recorder.rawButtons = reportButtons(); // the press on the window's own button
    g_recorder.ownPress = true;
    g_recorder.cam = reportCam();
    g_recorder.w = g.winW; g_recorder.h = g.winH;
}
void reportRecordFrame() { // right after ImGui::NewFrame
    ReportRecorder& r = g_recorder;
    if (!r.file) return;
    const ImGuiIO& io = ImGui::GetIO();
    ++r.frame;
    r.time += io.DeltaTime;
    std::string line;
    char n[96];
    const int raw = reportButtons();
    const bool over = reportOwns(GImGui->HoveredWindow), held = raw || r.rawButtons;
    if (raw && !r.rawButtons) r.ownPress = over;
    const bool own = held ? r.ownPress : over;
    const bool away = own || !ImGui::IsMousePosValid();
    // A held drag goes by how far the mouse moved: wrapCursor jumps it across the view without that being a move.
    const ImVec2 now = viewMouse();
    const ImVec2 at = away ? r.at : r.rawButtons && !r.away ? ImVec2(r.at.x + io.MouseDelta.x, r.at.y + io.MouseDelta.y) : now;
    if (away && !r.away) line += " m=off";
    else if (!away && (r.away || at.x != r.at.x || at.y != r.at.y)) { std::snprintf(n, sizeof n, " m=%.6g,%.6g", at.x, at.y); line += n; }
    r.away = away; r.at = at; r.rawButtons = raw;
    const int buttons = own ? 0 : raw;
    if (buttons != r.buttons) line += " b=" + std::to_string(r.buttons = buttons);
    if (!own && (io.MouseWheel != 0 || io.MouseWheelH != 0)) { std::snprintf(n, sizeof n, " w=%.6g,%.6g", io.MouseWheel, io.MouseWheelH); line += n; }
    const bool typing = reportOwns(GImGui->ActiveIdWindow) || reportBoxing();
    const int mods = typing ? 0 : (io.KeyCtrl ? 1 : 0) | (io.KeyShift ? 2 : 0) | (io.KeyAlt ? 4 : 0) | (io.KeySuper ? 8 : 0);
    if (mods != r.mods) line += " mods=" + std::to_string(r.mods = mods);
    for (int k = ImGuiKey_NamedKey_BEGIN; k < ImGuiKey_GamepadStart; ++k) {
        const bool down = !typing && k != ImGuiKey_F9 && ImGui::IsKeyDown((ImGuiKey)k);
        if (down == (r.keys.count(k) > 0)) continue;
        if (down) r.keys.insert(k); else r.keys.erase(k);
        line += std::string(down ? " +" : " -") + ImGui::GetKeyName((ImGuiKey)k);
    }
    if (!typing && io.InputQueueCharacters.Size) {
        line += " c=";
        for (int i = 0; i < io.InputQueueCharacters.Size; ++i) line += (i ? "," : "") + std::to_string((unsigned)io.InputQueueCharacters[i]);
    }
    if (const std::string cam = reportCam(); cam != r.cam) line += " cam=" + (r.cam = cam);
    if (g.winW != r.w || g.winH != r.h) { r.w = g.winW; r.h = g.winH; line += " size=" + std::to_string(r.w) + "," + std::to_string(r.h); }
    if (line.empty()) return;
    std::fprintf(r.file, "%d %.4f%s\n", r.frame, r.time, line.c_str());
    std::fflush(r.file); // a crash is worth a report too
}

// --- The window ---
void reportWant(ReportDraft::What what, const std::string& folder) { g_report.wanted.push_back({what, folder, ImGui::GetFrameCount()}); }
std::string reportNextScene(const std::string& kind) {
    int n = 1;
    if (const auto have = reportScenes(kind); !have.empty()) n = std::atoi(have.back().c_str() + kind.size() + 1) + 1;
    for (const auto& w : g_report.wanted) if (std::filesystem::path(w.folder).filename().string().rfind(kind + "-", 0) == 0) ++n;
    return (std::filesystem::path(reportDraftFolder()) / (kind + "-" + std::to_string(n))).string();
}
void reportBegin() { // the part as it is now, which later tries don't change
    g_report.created = reportTime("%Y-%m-%d %H:%M:%S");
    g_report.part = g.path.empty() ? "Untitled" : codePageToUtf8(g.path);
    reportWant(ReportDraft::Start, (std::filesystem::path(reportDraftFolder()) / "start").string());
    reportSaveDraft();
}
void reportClear() {
    std::error_code ec;
    if (reportRecording()) { std::fclose(g_recorder.file); g_recorder = {}; }
    g_report.wanted.clear();
    std::filesystem::remove_all(reportDraftFolder(), ec);
    g_report.title[0] = g_report.text[0] = 0;
    g_report.followUp = false;
    g_report.kind = 0;
    g_report.boxing.clear(); g_report.boxIn = 0;
    g_report.follow.clear(); g_report.created.clear(); g_report.part.clear();
}
void openReport() {
    if (g_replaying) return;
    if (!g_report.loaded) { // the draft left from last time, also after closing Argon
        g_report.loaded = true;
        std::error_code ec;
        if (std::filesystem::exists(std::filesystem::path(reportDraftFolder()) / "report.txt", ec)) {
            auto f = reportFields(reportDraftFolder());
            std::snprintf(g_report.title, sizeof g_report.title, "%s", f["title"].c_str());
            std::snprintf(g_report.text, sizeof g_report.text, "%s", f["description"].c_str());
            g_report.created = f["created"]; g_report.part = f["file"]; g_report.follow = f["follow-up of"];
            g_report.followUp = !g_report.follow.empty();
            for (int k = 0; k < 3; ++k) if (f["about"] == kReportKinds[k]) g_report.kind = k;
        }
    }
    reportListEntries();
    // Nothing in it yet: it begins now, on the part as it is now.
    if (!g_report.title[0] && !g_report.text[0] && reportScenes("capture").empty() && reportScenes("recording").empty() && g_report.wanted.empty()) reportBegin();
    g_report.open = true;
}
void reportBackToView() { if (!g_testRun) SetForegroundWindow(g.hwnd); } // keys go to the view again, not to the report
void reportCapture() {
    if (g_replaying || reportBoxing()) return;
    openReport();
    reportWant(ReportDraft::Capture, reportNextScene("capture"));
}
void reportToggleRecording() {
    if (g_replaying) return;
    for (const auto& w : g_report.wanted) if (w.what == ReportDraft::RecordStart || w.what == ReportDraft::RecordEnd) return;
    if (reportRecording()) { reportWant(ReportDraft::RecordEnd, (std::filesystem::path(g_recorder.folder) / "end").string()); return; }
    openReport();
    reportWant(ReportDraft::RecordStart, reportNextScene("recording"));
}
void reportSend() {
    if (!g_report.title[0]) std::snprintf(g_report.title, sizeof g_report.title, "%s", std::string(g_report.text).substr(0, std::string(g_report.text).find('\n')).substr(0, 80).c_str());
    const std::filesystem::path draft = reportDraftFolder();
    reportSaveDraft(reportTime("%Y-%m-%d %H:%M:%S"));
    const std::vector<std::string> log = reportLines(reportRead(dataPath("argon.log")));
    std::string tail;
    for (size_t i = log.size() > 600 ? log.size() - 600 : 0; i < log.size(); ++i) tail += log[i] + "\n";
    reportWrite(draft / "log.txt", tail);
    std::error_code ec;
    std::string id = reportTime("%Y%m%d-%H%M%S");
    for (int n = 2; std::filesystem::exists(std::filesystem::path(reportsFolder()) / id, ec); ++n) id = reportTime("%Y%m%d-%H%M%S") + "-" + std::to_string(n);
    std::filesystem::rename(draft, std::filesystem::path(reportsFolder()) / id, ec);
    if (ec) { g.status = "The report wasn't sent, and is still here: " + ec.message(); return; }
    const std::string title = g_report.title;
    logLine("mark", "report " + id + ": " + title);
    reportClear();
    g_report.open = false;
    g.status = "Issue reported: " + title;
}
// Once the frame is drawn and before it's swapped. A picture asked for by the window waits a frame when the window is in it.
void reportAfterRender(int w, int h) {
    while (!g_report.wanted.empty()) {
        const ReportDraft::Wanted want = g_report.wanted.front();
        if (g_report.merged && want.frame == ImGui::GetFrameCount()) return;
        g_report.wanted.erase(g_report.wanted.begin());
        const bool ok = reportSaveScene(want.folder, w, h);
        if (want.what == ReportDraft::RecordStart && ok) { reportRecordBegin(want.folder); g.status = "Recording what the mouse and keyboard do in Argon."; }
        if (want.what == ReportDraft::RecordEnd && reportRecording()) {
            std::fprintf(g_recorder.file, "%d %.4f end\n", g_recorder.frame, g_recorder.time);
            std::fclose(g_recorder.file);
            g_recorder = {};
            g.status = "Recording kept in the report.";
        }
        if (want.what == ReportDraft::Capture && ok) {
            g.status = "Capture added to the report.";
            g_report.boxing = want.folder;
            g_report.boxIn = 0;
            g.treeRowAt.clear(); g_quickAt.clear(); // drawn again next frame: only those on show, for reportSaveBox
        }
        if (want.what != ReportDraft::Start) reportSaveDraft();
    }
}
void reportWindow() {
    reportBoxOverlay();
    if (!g_report.open) { g_report.merged = false; return; }
    if (reportBoxing()) return; // out of the way of the box
    if (g_report.merged && !g_report.wanted.empty()) return; // out of the picture
    const float width = 440;
    ImGui::SetNextWindowPos(ImVec2(g.viewMax.x - 24, g.viewMin.y + 70), ImGuiCond_FirstUseEver, ImVec2(1, 0));
    bool open = true;
    if (beginDialog(kReportTitle, &open, ImGuiWindowFlags_NoDocking | ImGuiWindowFlags_AlwaysAutoResize, false, true)) {
        g_report.merged = ImGui::GetWindowViewport() == ImGui::GetMainViewport();
        auto spot = [](const char* name) { const ImVec2 a = ImGui::GetItemRectMin(), b = ImGui::GetItemRectMax(), o = viewOrigin(); g_report.at[name] = ImVec2((a.x + b.x) / 2 - o.x, (a.y + b.y) / 2 - o.y); };
        // ImGui ignores other windows' buttons while a menu is open: Stop took two clicks, and an open menu couldn't be captured.
        auto overPopups = [](const char* label, int kind) { ImGui::PushItemFlag(ImGuiItemFlags_NoWindowHoverableCheck, true); const bool hit = dialogButton(label, kind); ImGui::PopItemFlag(); return hit; };
        if (reportRecording()) { // small, out of the way
            ImGui::AlignTextToFramePadding();
            ImGui::TextColored(kRed, "Recording  %d:%02d", (int)g_recorder.time / 60, (int)g_recorder.time % 60);
            ImGui::SameLine(0, 24);
            if (overPopups("Stop recording", 0)) reportToggleRecording();
            spot("record");
            ImGui::TextDisabled("Redo the steps in Argon. Nothing outside Argon is recorded.");
        } else {
            bool changed = false;
            ImGui::TextUnformatted("Title");
            if (ImGui::IsWindowAppearing() && !g_report.title[0]) ImGui::SetKeyboardFocusHere(); // one already written would be selected whole, and typed over
            ImGui::SetNextItemWidth(width);
            changed |= textBox("##reporttitle", g_report.title, sizeof g_report.title);
            ImGui::AlignTextToFramePadding();
            ImGui::TextUnformatted("About");
            for (int k : {1, 2}) { ImGui::SameLine(0, 16); if (radioDot(kReportKinds[k], g_report.kind == k)) { g_report.kind = k; changed = true; } spot(kReportKinds[k]); }
            ImGui::BeginDisabled(g_reportEntries.empty());
            if (tickBox("Follow-up", &g_report.followUp)) { reportListEntries(); changed = true; }
            ImGui::EndDisabled();
            if (ImGui::IsItemHovered(ImGuiHoveredFlags_AllowWhenDisabled)) ImGui::SetTooltip(g_reportEntries.empty() ? "No other report to follow." : "This issue continues one already reported.");
            if (g_report.followUp && !g_reportEntries.empty()) {
                auto chosen = std::find_if(g_reportEntries.begin(), g_reportEntries.end(), [](const ReportEntry& e) { return e.id == g_report.follow; });
                if (chosen == g_reportEntries.end()) { chosen = g_reportEntries.begin(); g_report.follow = chosen->id; changed = true; } // the last one
                ImGui::SetNextItemWidth(width);
                if (beginDropDown("##reportfollow", chosen->title.c_str())) {
                    for (const ReportEntry& e : g_reportEntries) {
                        ImGui::PushID(e.id.c_str());
                        if (dropRow(e.title.c_str(), e.id == g_report.follow)) { g_report.follow = e.id; changed = true; }
                        ImGui::PopID();
                    }
                    endDropDown();
                }
            }
            ImGui::TextUnformatted("Description");
            changed |= ImGui::InputTextMultiline("##reporttext", g_report.text, sizeof g_report.text, ImVec2(width, ImGui::GetTextLineHeight() * 9), ImGuiInputTextFlags_WordWrap);
            if (changed) reportSaveDraft();
            ImGui::Dummy(ImVec2(0, 2));
            if (overPopups("Add capture", 1)) { reportCapture(); reportBackToView(); }
            spot("capture");
            if (ImGui::IsItemHovered()) ImGui::SetTooltip("Saves what you see now: the picture, the camera, the part, and what's hidden or shown.\nThen drag a box around the problem, in the view or on any panel.\nCtrl+F9 does it with the mouse where it is.");
            ImGui::SameLine(0, kDialogGap);
            if (dialogButton("Record inputs", 1)) { reportToggleRecording(); reportBackToView(); }
            spot("record");
            if (ImGui::IsItemHovered()) ImGui::SetTooltip("Records the clicks and keys you make in Argon until you stop it, for issues that need several steps.\nCtrl+Shift+F9 starts and stops it.");
            for (const char* kind : {"capture", "recording"})
                for (const std::string& name : reportScenes(kind)) {
                    ImGui::PushID(name.c_str());
                    ImGui::AlignTextToFramePadding();
                    ImGui::Text("%s %s", kind[0] == 'c' ? "Capture" : "Recording", name.c_str() + std::strlen(kind) + 1);
                    ImGui::SameLine(110);
                    if (ImGui::SmallButton("Remove")) { std::error_code ec; std::filesystem::remove_all(std::filesystem::path(reportDraftFolder()) / name, ec); }
                    ImGui::PopID();
                }
            ImGui::PushTextWrapPos(ImGui::GetCursorPosX() + width);
            ImGui::TextDisabled("Goes with it: %s, as it was on %s.", g_report.part.substr(g_report.part.find_last_of("\\/") + 1).c_str(), g_report.created.substr(0, 16).c_str());
            ImGui::PopTextWrapPos();
            if (ImGui::SmallButton("Use the part as it is now")) reportBegin();
            ImGui::Dummy(ImVec2(0, 6));
            ImGui::BeginDisabled(!g_report.title[0] && !g_report.text[0]);
            const bool send = dialogButton("Send", 0);
            spot("send");
            ImGui::EndDisabled();
            ImGui::SameLine(0, kDialogGap);
            if (dialogButton("Start over", 1)) { reportClear(); reportBegin(); }
            if (ImGui::IsItemHovered()) ImGui::SetTooltip("Empties this report, with its captures and recordings.");
            ImGui::SameLine(0, kDialogGap);
            if (dialogButton("Close", 2)) open = false;
            if (ImGui::IsItemHovered()) ImGui::SetTooltip("What you wrote stays here until you send it.");
            if (send) reportSend();
        }
        endDialog(false);
    }
    if (!open) { if (reportRecording()) reportToggleRecording(); g_report.open = false; } // it never records unseen
}

// --- Replaying a scene ---
// Argon.exe --report <scene folder> <out.png> [at=<seconds>]: the scene again in a window behind the others, with the
// user's settings, layout and window size. A recording's inputs are played frame by frame with their own times; at= stops
// there. Writes <out.png> and <out.png>.txt, what came out unlike the user's. Exit codes: 0 the same, 41 the scene can't be
// read, 42 the part or the view's state differs. Everything it writes goes to <out.png>.data, never to the user's folder.
struct ReportReplay {
    std::filesystem::path scene;
    std::string out, state, cam;
    struct Step { int frame = 0; double time = 0; std::vector<std::string> does; };
    std::vector<Step> steps;
    size_t next = 0;
    int frame = 0, frames = 0, settle = 0;
    double stopAt = -1, time = 0;
    ImVec2 mouse{-1, -1};
    bool mouseOn = false, failed = false;
} g_replay;
const int kReplayWarm = 14; // frames before the inputs: the panels exist, the build is in, the state is set

void reportReplayStart(const char* scene, const char* out) { // before the first use of dataPath
    g_replaying = true;
    g_replay.scene = scene;
    g_replay.out = out;
    g_dataFolder = std::filesystem::absolute(std::string(out) + ".data").string();
    std::error_code ec;
    std::filesystem::remove_all(g_dataFolder, ec);
    std::filesystem::create_directories(g_dataFolder, ec);
    std::filesystem::copy_file(g_replay.scene / "settings.txt", std::filesystem::path(g_dataFolder) / "settings.txt", ec);
    for (int i = 4; i < __argc; ++i) if (std::string(__argv[i]).rfind("at=", 0) == 0) g_replay.stopAt = std::atof(__argv[i] + 3);
}
std::string reportStateLine(const std::string& state, const std::string& key) {
    for (const std::string& line : reportLines(state)) if (line.rfind(key + "=", 0) == 0) return line.substr(key.size() + 1);
    return {};
}
void reportReplaySize(const std::string& size) {
    int w = 0, h = 0;
    if (std::sscanf(size.c_str(), "%d,%d", &w, &h) == 2 && w > 0 && h > 0) SetWindowPos(g.hwnd, HWND_BOTTOM, 0, 0, w, h, SWP_NOACTIVATE);
}
void reportReplayLoad() { // once ImGui and the settings are up
    ReportReplay& r = g_replay;
    ImGuiIO& io = ImGui::GetIO();
    io.ConfigFlags &= ~ImGuiConfigFlags_ViewportsEnable; // floating panels stay inside, not over the user's screen
    io.ConfigInputTrickleEventQueue = false;             // a frame gets all that its line says
    static std::string clipboard; // the user's own is left alone
    ImGui::GetPlatformIO().Platform_SetClipboardTextFn = [](ImGuiContext*, const char* text) { clipboard = text; };
    ImGui::GetPlatformIO().Platform_GetClipboardTextFn = [](ImGuiContext*) { return clipboard.c_str(); };
    using SwapFn = BOOL(WINAPI*)(int);
    if (auto swap = (SwapFn)wglGetProcAddress("wglSwapIntervalEXT")) swap(0);
    r.state = reportRead(r.scene / "state.txt");
    const std::string copy = (std::filesystem::path(g_dataFolder) / "part.anv").string(); // a recorded Ctrl+S saves here
    std::error_code ec;
    std::filesystem::copy_file(r.scene / "part.anv", copy, ec);
    Part p;
    std::string why;
    if (r.state.empty() || !loadProject(copy, p, &why)) { reportWrite(r.out + ".txt", "can't read " + r.scene.string() + " " + why + "\n"); r.failed = true; return; }
    p.folder = reportStateLine(r.state, "folder");
    g.part = std::move(p);
    g.path = copy;
    g.savedText = serializeProject(g.part);
    showNewPart();
    r.cam = reportStateLine(r.state, "cam");
    const std::string layout = reportRead(r.scene / "layout.ini");
    if (!layout.empty()) ImGui::LoadIniSettingsFromMemory(layout.c_str(), layout.size());
    reportReplaySize(reportStateLine(r.state, "window"));
    r.mouseOn = std::sscanf(reportStateLine(r.state, "mouse").c_str(), "%f,%f", &r.mouse.x, &r.mouse.y) == 2;
    for (const std::string& line : reportLines(reportRead(r.scene / "input.txt"))) {
        ReportReplay::Step s;
        std::stringstream in(line);
        if (!(in >> s.frame >> s.time)) continue;
        for (std::string token; in >> token;) s.does.push_back(token);
        r.steps.push_back(s);
    }
    if (!r.steps.empty()) r.mouseOn = false; // its first line places it
}
bool reportReplayDone() { return g_replay.next >= g_replay.steps.size() || (g_replay.stopAt >= 0 && g_replay.time >= g_replay.stopAt); }
void reportReplayBefore() { // right before ImGui::NewFrame
    ReportReplay& r = g_replay;
    if (r.failed) return;
    ImGuiIO& io = ImGui::GetIO();
    io.DeltaTime = 1 / 60.0f;
    ++r.frames;
    if (r.frames == kReplayWarm - 6) reportApplyState(r.state);
    if (r.frames >= kReplayWarm && !reportReplayDone()) {
        const ReportReplay::Step& s = r.steps[r.next];
        const int from = r.next ? r.steps[r.next - 1].frame : 0;
        const double since = r.next ? r.steps[r.next - 1].time : 0;
        io.DeltaTime = std::max(1e-5f, float((s.time - since) / std::max(1, s.frame - from)));
        r.time += io.DeltaTime;
        if (++r.frame >= s.frame) {
            ++r.next;
            for (const std::string& d : s.does) {
                const char* v = d.c_str() + d.find('=') + 1;
                if (d == "m=off") r.mouseOn = false;
                else if (d.rfind("m=", 0) == 0) r.mouseOn = std::sscanf(v, "%f,%f", &r.mouse.x, &r.mouse.y) == 2;
                else if (d.rfind("cam=", 0) == 0) r.cam = v;
                else if (d.rfind("size=", 0) == 0) reportReplaySize(v);
                else if (d.rfind("w=", 0) == 0) { float x = 0, y = 0; std::sscanf(v, "%f,%f", &y, &x); io.AddMouseWheelEvent(x, y); }
                else if (d.rfind("mods=", 0) == 0) {
                    const int m = std::atoi(v);
                    io.AddKeyEvent(ImGuiMod_Ctrl, m & 1); io.AddKeyEvent(ImGuiMod_Shift, m & 2); io.AddKeyEvent(ImGuiMod_Alt, m & 4); io.AddKeyEvent(ImGuiMod_Super, m & 8);
                } else if (d.rfind("c=", 0) == 0) { std::stringstream list(v); for (std::string c; std::getline(list, c, ',');) io.AddInputCharacter((unsigned)std::atoi(c.c_str())); }
                else if (d[0] == '+' || d[0] == '-') {
                    for (int k = ImGuiKey_NamedKey_BEGIN; k < ImGuiKey_GamepadStart; ++k) if (d.substr(1) == ImGui::GetKeyName((ImGuiKey)k)) io.AddKeyEvent((ImGuiKey)k, d[0] == '+');
                }
            }
            // The place first, then the buttons, as a click needs.
            if (r.mouseOn) io.AddMousePosEvent(r.mouse.x + viewOrigin().x, r.mouse.y + viewOrigin().y);
            for (const std::string& d : s.does) if (d.rfind("b=", 0) == 0) { const int b = std::atoi(d.c_str() + 2); for (int i = 0; i < 5; ++i) io.AddMouseButtonEvent(i, b & (1 << i)); }
        }
    }
    if (r.mouseOn) io.AddMousePosEvent(r.mouse.x + viewOrigin().x, r.mouse.y + viewOrigin().y);
    else io.AddMousePosEvent(-FLT_MAX, -FLT_MAX);
    // The user's own camera each frame, so a turn eased or wrapped differently can't add up. A part's camera moves it itself.
    if (r.frames >= kReplayWarm - 6 && !g_camView.on) reportSetCam(r.cam);
}
int reportReplayAfter(int w, int h) { // -1 while it goes on, else the exit code
    ReportReplay& r = g_replay;
    if (r.failed) return 41;
    if (r.frames < kReplayWarm || !reportReplayDone() || ++r.settle < 6) return -1;
    std::string note;
    const std::vector<unsigned char> px = reportPixels(w, h);
    writePngBgra(r.out, w, h, px, nullptr);
    int box[4]; // the user's box, cut out of this picture too
    if (std::sscanf(reportStateLine(reportRead(r.scene / "box.txt"), "box").c_str(), "%d,%d,%d,%d", box, box + 1, box + 2, box + 3) == 4 &&
        reportStateLine(reportRead(r.scene / "box.txt"), "picture") == "picture.png") reportCrop(r.out, r.out + ".box.png", box);
    const bool played = !r.steps.empty(), stopped = r.next < r.steps.size();
    const std::filesystem::path end = played ? r.scene / "end" : r.scene;
    int code = 0;
    std::error_code ec;
    if (played) note += "played " + std::to_string(r.next) + " of " + std::to_string(r.steps.size()) + " input lines, " + numberText(r.time) + " s\n";
    if (stopped) note += "stopped at " + numberText(r.stopAt) + " s, so nothing is compared\n";
    else if (!std::filesystem::exists(end / "state.txt", ec)) note += "the recording was never stopped (a crash?), so there's no end to compare with\n";
    else {
        const bool same = serializeProject(g.part) == reportRead(end / "part.anv");
        note += same ? "part: the same\n" : "part: DIFFERS\n";
        const std::string want = reportRead(end / "state.txt"), have = reportState();
        const std::vector<std::string> a = reportLines(want), b = reportLines(have);
        std::string unlike;
        for (const std::string& line : a) if (line.rfind("mouse=", 0) && line.rfind("folder=", 0) && line.rfind("view=", 0) && std::find(b.begin(), b.end(), line) == b.end()) unlike += "  the user had " + line + "\n";
        for (const std::string& line : b) if (std::find(a.begin(), a.end(), line) == a.end()) unlike += "  here it is   " + line + "\n";
        note += unlike.empty() ? "view: the same\n" : "view: DIFFERS\n" + unlike;
        if (!same || !unlike.empty()) code = 42;
        int pw = 0, ph = 0;
        std::vector<uint32_t> was;
        if (readImageRgba((end / "picture.png").string(), pw, ph, was, nullptr)) {
            if (pw != w || ph != h) note += "picture: " + std::to_string(w) + "x" + std::to_string(h) + ", the user's is " + std::to_string(pw) + "x" + std::to_string(ph) + "\n";
            else {
                size_t off = 0;
                for (size_t i = 0; i < was.size(); ++i) {
                    int most = 0;
                    for (int k = 0; k < 3; ++k) most = std::max(most, std::abs(int((was[i] >> (8 * k)) & 255) - int(px[i * 4 + 2 - k])));
                    off += most > 32;
                }
                char line[80];
                std::snprintf(line, sizeof line, "picture: %.2f%% of the pixels differ\n", 100.0 * off / std::max<size_t>(1, was.size()));
                note += line;
            }
        }
    }
    if (!g.error.empty()) note += "error shown: " + g.error + "\n";
    if (!g.status.empty()) note += "status shown: " + g.status + "\n";
    reportWrite(r.out + ".txt", note);
    return code;
}

// --- The check: Argon.exe --reporttest <out.png> <file.anv> ---
// A simulated user reports an issue on that part, in <out.png>.data; then each of its scenes is replayed by another Argon.
// What failed goes to <out.png>.log.
HANDLE reportTestReplay(const std::string& scene, const std::string& out) {
    wchar_t exe[MAX_PATH];
    GetModuleFileNameW(nullptr, exe, MAX_PATH);
    std::wstring line = L"\"" + std::wstring(exe) + L"\" --report \"" + std::filesystem::path(scene).wstring() + L"\" \"" + std::filesystem::path(out).wstring() + L"\"";
    STARTUPINFOW start{sizeof(start)};
    PROCESS_INFORMATION child{};
    if (!CreateProcessW(nullptr, line.data(), nullptr, nullptr, FALSE, 0, nullptr, nullptr, &start, &child)) return nullptr;
    CloseHandle(child.hThread);
    return child.hProcess;
}
int reportTestStep(const std::string& out) { // -1 while it goes on, else the exit code
    static int step = 0, wait = 10;
    static std::string startCam, captureCam, firstId, under;
    if (wait-- > 0) return -1;
    wait = 4;
    std::string why;
    auto press = [&](const char* button) { t.x = g_report.at[button].x; t.y = g_report.at[button].y; t.mouseOn = true; };
    const double vx = g.viewMin.x - viewOrigin().x + (g.viewMax.x - g.viewMin.x) * 0.3, vy = g.viewMin.y - viewOrigin().y + (g.viewMax.y - g.viewMin.y) * 0.6;
    const std::filesystem::path draft = reportDraftFolder();
    auto stateOf = [&](const std::filesystem::path& scene) { return reportRead(scene / "state.txt"); };
    switch (step++) {
    case 0: // a view nobody would guess, rolled, with things hidden
        g.cam.orbit(140, -60, 0.01);
        for (int k = 0; k < 3; ++k) { const double r = g.cam.right[k], u = g.cam.up[k]; g.cam.right[k] = r * 0.8 + u * 0.6; g.cam.up[k] = u * 0.8 - r * 0.6; }
        g.cam.dist *= 0.7;
        setPlaneHidden(0, true);
        setBodiesShown(g.showSolids, false);
        g.showOrigin = false; g.display = 1; g.edgeView = EdgeView::Off;
        if (const auto& bodies = partBodies(); !bodies.empty()) g.part.hiddenRoots.insert(*bodies[0].roots.begin());
        ++g.drawStamp;
        startCam = reportCam();
        break;
    case 1: openReport(); break;
    case 2: t.typed = "Fillet goes the wrong way"; break;
    case 3: // turned while writing: the start stays as it was
        if (std::string(g_report.title) != "Fillet goes the wrong way") why = "the title box should have the keyboard when the window opens: " + std::string(g_report.title);
        g.cam.orbit(50, 20, 0.01);
        setBodiesShown(g.showSolids, true); // the body that isn't hidden, for the box to find a face
        captureCam = reportCam();
        break;
    case 4: press("capture"); break;
    case 5: t.left = true; break;
    case 6: t.left = false; break;
    case 7:
        if (reportStateLine(stateOf(draft / "start"), "cam") != startCam) why = "the start scene should have the view the report was begun in";
        else if (reportStateLine(stateOf(draft / "capture-1"), "cam") != captureCam) why = "the capture should have the view on screen";
        if (!why.empty()) break;
        { // the box, from inside the tree to over the part
            static int drag = 0;
            switch (drag++) {
            case 0: if (!reportBoxing()) why = "a capture should ask for its box"; t.x = 40; t.y = 205; break;
            case 1: t.left = true; break;
            case 2: t.x = 1000; t.y = 700; break;
            case 3: t.left = false; break;
            case 4: {
                const std::string text = reportRead(draft / "capture-1" / "box.txt");
                if (reportBoxing() || reportStateLine(text, "box") != "40,205,1000,700" || text.find("window=Feature Tree") == std::string::npos || text.find("tree row=f:") == std::string::npos || text.find("face=") == std::string::npos ||
                    !std::filesystem::exists(draft / "capture-1" / "box.png")) why = "the box should be saved with what it's over:\n" + text;
                press("Interface"); break;
            }
            case 5: t.left = true; break;
            case 6: t.left = false; break;
            default: if (g_report.kind != 1) why = "a click on Interface should choose it"; press("record"); if (why.empty()) return -1;
            }
            if (why.empty()) { --step; return -1; }
        }
        break;
    case 8: t.left = true; break;
    case 9: t.left = false; wait = 8; break;
    case 10: if (!reportRecording()) why = "Record inputs should have started"; t.x = vx; t.y = vy; break;
    case 11: t.right = true; break;
    case 12: t.x += 70; t.y += 25; break;
    case 13: t.x += 40; break;
    case 14: t.right = false; break;
    case 15: t.tap = ImGuiKey_F2; break; // quads
    case 16: t.x = (g.viewMin.x + g.viewMax.x) / 2 - viewOrigin().x; t.y = (g.viewMin.y + g.viewMax.y) / 2 - viewOrigin().y; t.left = true; break;
    case 17: t.left = false; break;
    case 18: setBodiesShown(g.showSolids, g.showSurfaces); press("record"); break;
    case 19: // the click on the face left a popup open: Stop has to work on the first click all the same
        under = GImGui->OpenPopupStack.Size ? "with a popup open" : "with no popup open";
        t.left = true; break;
    case 20: t.left = false; wait = 8; break;
    case 21: {
        if (reportRecording() || !std::filesystem::exists(draft / "recording-1" / "end" / "part.anv")) { why = "Stop should have ended the recording, " + under; break; }
        const std::string input = reportRead(draft / "recording-1" / "input.txt");
        if (input.find("+F2") == std::string::npos || input.find("b=2") == std::string::npos || input.find("b=1") == std::string::npos) why = "the drag, the key and the click should be recorded:\n" + input;
        else if (reportStateLine(stateOf(draft / "recording-1" / "end"), "display") != "2") why = "F2 should have shown the quads";
        g_report.open = false; g_report.loaded = false; g_report.title[0] = 0; // as if Argon was closed and opened again
        break;
    }
    case 22:
        openReport();
        if (std::string(g_report.title) != "Fillet goes the wrong way" || reportScenes("capture").size() != 1 || g_report.kind != 1) why = "an unsent report should still be there after a restart";
        break;
    case 23: std::snprintf(g_report.text, sizeof g_report.text, "First line\nsecond: line"); break;
    case 24: press("send"); break;
    case 25: t.left = true; break;
    case 26: t.left = false; break;
    case 27: {
        reportListEntries();
        if (g_reportEntries.size() != 1 || std::filesystem::exists(draft)) { why = "sending should leave one report and no draft: " + g.status; break; }
        firstId = g_reportEntries[0].id;
        auto f = reportFields(std::filesystem::path(reportsFolder()) / firstId);
        if (f["title"] != "Fillet goes the wrong way" || f["description"] != "First line\nsecond: line" || f["sent"].empty()) { why = "report.txt should read back as written"; break; }
        openReport();
        g_report.followUp = true;
        std::snprintf(g_report.text, sizeof g_report.text, "Still does");
        break;
    }
    case 28: if (g_report.follow != firstId) why = "a follow-up should start on the last report"; press("send"); break;
    case 29: t.left = true; break;
    case 30: t.left = false; break;
    case 31: {
        reportListEntries();
        if (g_reportEntries.size() != 2 || reportFields(std::filesystem::path(reportsFolder()) / g_reportEntries[0].id)["follow-up of"] != firstId || g_reportEntries[0].title != "Still does") { why = "the follow-up should name what it follows, and its first line be its title"; break; }
        const std::vector<std::string> scenes = {"start", "capture-1", "recording-1"};
        std::vector<HANDLE> running; // side by side
        for (const std::string& scene : scenes) running.push_back(reportTestReplay((std::filesystem::path(reportsFolder()) / firstId / scene).string(), out + "." + scene + ".png"));
        for (size_t i = 0; i < scenes.size(); ++i) {
            const std::string& scene = scenes[i];
            const std::string to = out + "." + scene + ".png";
            DWORD code = 99;
            if (running[i]) {
                if (WaitForSingleObject(running[i], 180000) == WAIT_TIMEOUT) TerminateProcess(running[i], 98);
                GetExitCodeProcess(running[i], &code);
                CloseHandle(running[i]);
            }
            const std::string note = reportRead(to + ".txt");
            double off = 100;
            if (const size_t at = note.find("picture: "); at != std::string::npos) std::sscanf(note.c_str() + at, "picture: %lf%%", &off);
            if (code || off > 1) why += scene + " replayed with code " + std::to_string(code) + ":\n" + note;
        }
        if (why.empty()) return 0;
        break;
    }
    }
    if (why.empty()) return -1;
    reportWrite(out + ".log", "step " + std::to_string(step - 1) + ": " + why + "\n");
    return step;
}
