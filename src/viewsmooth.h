// Smoothing the 3D view's edges. Part of app.cpp, included there. See Design.md, "A still view is averaged".
//
// Settled, a pixel is the average of the plain view and shifted ones (each moved by part of a pixel, weighted by distance
// from the pixel's center), as Blender's viewport does: multisampling alone blends only inside one pixel. Only what
// changed is worked out again: each frame's plain view is compared with what was averaged, in tiles, and the pixels that
// differ start over alone, the shifted views drawn just inside the rectangle that holds them. Until they settle they show
// the plain view softened by the same blur, from the picture already drawn, so an edge that lights up is never raw.
// While the view turns or zooms everything changes, so a frame is smoothed on its own, by a few views or the blur. A pan
// in orthographic only slides the picture: what's finished slides with it, and only what comes into view is worked out.
// What's drawn after drawScene (sketches, the planes' names, handles, the UI) stays as it is.
constexpr double kViewSmoothSigma = 0.45, kViewSmoothReach = 1.2; // pixels: the weight's spread, and how far the shifts reach each way
constexpr int kSmoothTile = 16, kSmoothMargin = 2;                // pixels: a tile's side, and how far a change reaches round itself
struct ViewSmooth {
    unsigned fbo = 0, plain = 0, base = 0, frame = 0; // this plain view; the one each pixel's average started from; a shifted one (RGBA8)
    unsigned accum2 = 0, until2 = 0;                  // what a pan slides those two into
    unsigned accum = 0, until = 0, tiles = 0;         // the weighted sum (RGBA16F, weight in alpha); the view number each pixel is done at (R32F); changed tiles
    unsigned tileProgram = 0, untilProgram = 0, startProgram = 0, addProgram = 0, showProgram = 0, slideProgram = 0;
    unsigned timer = 0;
    bool tried = false, timing = false;
    int w = 0, h = 0, across = 0, down = 0;
    bool whole = false;            // the textures hold this view
    int next = 0;                  // the next shifted view's number, counted since the camera last moved
    std::vector<int> tileUntil;    // the view number each tile is done at
    int pending = 0;               // tiles not done
    double changedAt = -1;         // when a pixel last changed
    double costMs = 2;             // of one shifted view, over costTiles tiles
    int costTiles = 0, timedViews = 0, timedTiles = 0;
    double timedCpu = 0;
    unsigned plainTimer = 0;
    int plainTiming = 0;           // 2: waiting for the GPU's answer
    double plainCpu = 0, wholeMs = 0; // what drawing the plain view takes, lately: a shifted one over the whole view takes as long
    double mv[16] = {}, pr[16] = {}, dist = 0; // the camera last frame
    int views = 0, move = 0;       // the shifted views each pixel gets; the last movement: 0 a pan, 1 a turn, 2 a zoom
    double movedAt = -1, slidAt = -1; // when it last moved, and when a pan last slid the picture
    double staysUntil = -1;        // most of the picture didn't slide with a pan (an HDRI behind): not tried again before
    long long viewsDrawn = 0, tilesDrawn = 0; // for --perftest
} g_viewSmooth;
void drawScene(int w, int h);
static double halton(int i, int base) { double f = 1, r = 0; for (; i > 0; i /= base) { f /= base; r += f * (i % base); } return r; }

// What's going on in the view decides how much smoothing it gets; never more than a still view does.
int viewSmoothLevel(bool changing, bool sliding) {
    const ViewSmoothing& l = g.smoothing;
    const bool editing = !g.editing.empty() || g.dragging || buildRunning();
    return std::min(l.still, sliding ? l.pan : !changing ? l.still : editing ? l.editing : l.hover);
}
int viewSmoothMoving(int move) { return std::min(g.smoothing.still, move == 0 ? g.smoothing.pan : move == 1 ? g.smoothing.turn : g.smoothing.zoom); }
bool viewSmoothDone() { return !g_viewSmoothOn || g.smoothing.still < 2 || renderOn() || (g_viewSmooth.whole && !g_viewSmooth.pending); }

using TimerIdFn = void(__stdcall*)(unsigned, unsigned);
using TimerEndFn = void(__stdcall*)(unsigned);
using TimerResultFn = void(__stdcall*)(unsigned, unsigned, unsigned*);
// The plain view, timed: whether more views fit in a moving frame is judged by what this one takes now, not by the last
// time one was drawn, or a slow first one would keep them out for as long as the view moves.
void drawPlainView(int w, int h) {
    ViewSmooth& s = g_viewSmooth;
    static TimerIdFn begin = (TimerIdFn)wglGetProcAddress("glBeginQuery");
    static TimerEndFn end = (TimerEndFn)wglGetProcAddress("glEndQuery");
    static TimerResultFn result = (TimerResultFn)wglGetProcAddress("glGetQueryObjectuiv");
    if (!g_viewSmoothOn || !s.plainTimer || !begin || !end || !result || renderOn()) { drawScene(w, h); return; } // tracing fills its frames: no measure of the plain view
    if (s.plainTiming == 2) {
        unsigned ready = 0, ns = 0;
        result(s.plainTimer, 0x8867, &ready); // GL_QUERY_RESULT_AVAILABLE
        if (ready) {
            result(s.plainTimer, 0x8866, &ns); // GL_QUERY_RESULT
            const double ms = std::max(ns * 1e-6, s.plainCpu);
            s.wholeMs = s.wholeMs > 0 ? s.wholeMs + (std::min(ms, 4 * s.wholeMs) - s.wholeMs) * 0.2 : ms;
            s.plainTiming = 0;
        }
    }
    const bool timed = s.plainTiming == 0;
    LARGE_INTEGER t0, t1, freq;
    QueryPerformanceCounter(&t0);
    if (timed) begin(0x88BF, s.plainTimer); // GL_TIME_ELAPSED
    drawScene(w, h);
    if (!timed) return;
    end(0x88BF);
    QueryPerformanceCounter(&t1); QueryPerformanceFrequency(&freq);
    s.plainCpu = double(t1.QuadPart - t0.QuadPart) * 1000.0 / double(freq.QuadPart);
    s.plainTiming = 2;
}

// After drawScene has drawn the plain view.
void viewSmooth(int w, int h) {
    ViewSmooth& s = g_viewSmooth;
    if (!g_viewSmoothOn || !g.smoothing.still || renderOn() || !gpuHasFramebuffers() || w <= 0 || h <= 0) { s.whole = false; return; }
    using BlitFn = void(__stdcall*)(int, int, int, int, int, int, int, int, unsigned, unsigned);
    using GenQueriesFn = void(__stdcall*)(int, unsigned*);
    using BeginQueryFn = void(__stdcall*)(unsigned, unsigned);
    using EndQueryFn = void(__stdcall*)(unsigned);
    using QueryResultFn = void(__stdcall*)(unsigned, unsigned, unsigned*);
    static BlitFn blit = (BlitFn)wglGetProcAddress("glBlitFramebuffer");
    static GenQueriesFn genQueries = (GenQueriesFn)wglGetProcAddress("glGenQueries");
    static BeginQueryFn beginQuery = (BeginQueryFn)wglGetProcAddress("glBeginQuery");
    static EndQueryFn endQuery = (EndQueryFn)wglGetProcAddress("glEndQuery");
    static QueryResultFn queryResult = (QueryResultFn)wglGetProcAddress("glGetQueryObjectuiv");
    if (!blit || !genQueries || !beginQuery || !endQuery || !queryResult) return;
    if (!s.tried) {
        s.tried = true;
        const std::string vertex = "#version 130\nvoid main() { gl_Position = gl_Vertex; }";
        // 2 levels in 255 are rounding noise. Compared with what the average started from, so a slow drift counts too.
        const std::string differs = "#version 130\nuniform sampler2D a, b;\nbool differs(ivec2 p) { return texelFetch(b, p, 0).a < 0.5 || any(greaterThan(abs(texelFetch(a, p, 0).rgb - texelFetch(b, p, 0).rgb), vec3(2.5 / 255.0))); }\n"
                                    "bool near(ivec2 lo, ivec2 hi) { hi = min(hi, textureSize(a, 0) - 1); lo = max(lo, ivec2(0));\n"
                                    "    for (int y = lo.y; y <= hi.y; ++y) for (int x = lo.x; x <= hi.x; ++x) if (differs(ivec2(x, y))) return true;\n    return false; }\n";
        const std::string m = std::to_string(kSmoothMargin), side = std::to_string(kSmoothTile);
        std::string log;
        s.tileProgram = gpuProgram(vertex.c_str(), (differs + "void main() { ivec2 o = ivec2(gl_FragCoord.xy) * " + side + "; gl_FragColor = vec4(near(o - " + m + ", o + " + side + " - 1 + " + m + ") ? 1.0 : 0.0); }").c_str(), &log);
        s.untilProgram = gpuProgram(vertex.c_str(), (differs + "uniform float until;\nvoid main() { ivec2 p = ivec2(gl_FragCoord.xy); if (!near(p - " + m + ", p + " + m + ")) discard; gl_FragColor = vec4(until); }").c_str(), &log);
        s.startProgram = gpuProgram(vertex.c_str(), "#version 130\nuniform sampler2D a, untils; uniform float until;\n"
                                    "void main() { ivec2 p = ivec2(gl_FragCoord.xy); if (until >= 0.0 && texelFetch(untils, p, 0).r != until) discard; gl_FragColor = vec4(texelFetch(a, p, 0).rgb, 1.0); }", &log);
        s.addProgram = gpuProgram(vertex.c_str(), "#version 130\nuniform sampler2D a, untils; uniform float view, weight;\n"
                                  "void main() { ivec2 p = ivec2(gl_FragCoord.xy); if (view >= texelFetch(untils, p, 0).r) discard; gl_FragColor = vec4(texelFetch(a, p, 0).rgb * weight, weight); }", &log);
        // The blur the average comes to, over the plain view's own pixels: the change to the settled look hardly shows.
        s.showProgram = gpuProgram(vertex.c_str(), "#version 130\nuniform sampler2D a, sum; uniform float ramp, soft;\n"
                                   "vec3 at(ivec2 p) { return texelFetch(a, clamp(p, ivec2(0), textureSize(a, 0) - 1), 0).rgb; }\n"
                                   "void main() { ivec2 p = ivec2(gl_FragCoord.xy);\n"
                                   "    vec4 t = ramp > 0.0 ? texelFetch(sum, p, 0) : vec4(0.0); float settled = ramp > 0.0 ? clamp(((t.a - 1.0) / ramp - 0.4) / 0.5, 0.0, 1.0) : 0.0;\n"
                                   "    vec3 c = t.rgb / max(t.a, 1e-6);\n"
                                   "    if (settled < 1.0) { vec3 q = at(p);\n"
                                   "        if (soft > 0.5) { const float e = 0.1353, k = 0.0183;\n"
                                   "            q = (q + e * (at(p + ivec2(1, 0)) + at(p - ivec2(1, 0)) + at(p + ivec2(0, 1)) + at(p - ivec2(0, 1)))\n"
                                   "                   + k * (at(p + ivec2(1, 1)) + at(p + ivec2(1, -1)) + at(p + ivec2(-1, 1)) + at(p + ivec2(-1, -1)))) / (1.0 + 4.0 * (e + k)); }\n"
                                   "        c = mix(q, c, settled); }\n"
                                   "    gl_FragColor = vec4(c, 1.0); }", &log);
        s.slideProgram = gpuProgram(vertex.c_str(), "#version 130\nuniform sampler2D a; uniform float dx, dy;\n"
                                    "void main() { ivec2 p = ivec2(gl_FragCoord.xy) - ivec2(int(dx), int(dy));\n"
                                    "    gl_FragColor = any(lessThan(p, ivec2(0))) || any(greaterThanEqual(p, textureSize(a, 0))) ? vec4(0.0) : texelFetch(a, p, 0); }", &log);
        if (!s.slideProgram || !s.tileProgram || !s.untilProgram || !s.startProgram || !s.addProgram || !s.showProgram) { logLine("error", "view smoothing's shaders: " + log); g_viewSmoothOn = false; return; }
        genQueries(1, &s.timer);
        genQueries(1, &s.plainTimer);
    }
    if (!s.tileProgram) return;

    const unsigned kFramebuffer = 0x8D40, kRead = 0x8CA8, kColor0 = 0x8CE0;
    const int finished = std::clamp(g.smoothing.views, 4, 64), views = (g.smoothing.still == 2 ? finished / 2 : finished) - 1; // the shifted ones: the plain view is the first
    const double now = ImGui::GetTime();
    // What the camera did since the last frame.
    bool moved = false;
    int slideX = 0, slideY = 0;
    if (s.views != views) { s.whole = false; s.views = views; }
    if (s.dist > 0 && (std::memcmp(s.mv, g.mv, sizeof s.mv) || std::memcmp(s.pr, g.pr, sizeof s.pr))) {
        moved = true;
        bool turned = false;
        for (int c = 0; c < 3; ++c) for (int r = 0; r < 3; ++r) turned = turned || std::abs(g.mv[c * 4 + r] - s.mv[c * 4 + r]) > 1e-6;
        const bool scaled = std::abs(g.pr[0] - s.pr[0]) > 1e-7 * std::abs(s.pr[0]) || std::abs(g.pr[5] - s.pr[5]) > 1e-7 * std::abs(s.pr[5]) || std::abs(g.cam.dist - s.dist) > 1e-7 * s.dist;
        s.move = turned ? 1 : scaled ? 2 : 0;
        // Orthographic, a pan by whole pixels (panView makes them whole) moves every point of the picture alike.
        if (!turned && !scaled && g.ortho && now >= s.staysUntil) {
            const double dx = (g.mv[12] - s.mv[12]) * g.pr[0] * w / 2, dy = (g.mv[13] - s.mv[13]) * g.pr[5] * h / 2;
            if (std::abs(dx - std::round(dx)) < 0.02 && std::abs(dy - std::round(dy)) < 0.02 && std::abs(dx) < w && std::abs(dy) < h) {
                if (s.whole) { slideX = (int)std::round(dx); slideY = (int)std::round(dy); }
                moved = false;
                s.movedAt = -1; // not finished yet: it starts now, and slides as it finishes
                s.slidAt = now;
            }
        }
    }
    std::memcpy(s.mv, g.mv, sizeof s.mv); std::memcpy(s.pr, g.pr, sizeof s.pr); s.dist = g.cam.dist;
    if (moved) { s.movedAt = now; s.whole = false; }
    if (!s.fbo || s.w != w || s.h != h) {
        if (!s.fbo) { gl.GenFramebuffers(1, &s.fbo); for (unsigned* t : {&s.plain, &s.base, &s.frame, &s.accum, &s.until, &s.tiles, &s.accum2, &s.until2}) glGenTextures(1, t); }
        s.w = w; s.h = h;
        s.across = (w + kSmoothTile - 1) / kSmoothTile; s.down = (h + kSmoothTile - 1) / kSmoothTile;
        for (unsigned t : {s.plain, s.base, s.frame, s.accum, s.until, s.tiles, s.accum2, s.until2}) {
            glBindTexture(GL_TEXTURE_2D, t);
            glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_NEAREST);
            glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_NEAREST);
            const bool tile = t == s.tiles;
            glTexImage2D(GL_TEXTURE_2D, 0, t == s.accum || t == s.accum2 ? 0x881A : t == s.until || t == s.until2 ? 0x822E : GL_RGBA8, tile ? s.across : w, tile ? s.down : h, 0, GL_RGBA, GL_FLOAT, nullptr); // GL_RGBA16F, GL_R32F
        }
        glBindTexture(GL_TEXTURE_2D, 0);
        s.whole = false;
        slideX = slideY = 0;
    }

    auto resolve = [&](unsigned tex) { // the window's back buffer, multisampled, into tex; inside the scissor when there's one
        gl.BindFramebuffer(kFramebuffer, s.fbo);
        gl.FramebufferTexture2D(kFramebuffer, kColor0, GL_TEXTURE_2D, tex, 0);
        gl.BindFramebuffer(kRead, 0);
        glReadBuffer(GL_BACK); // the frame being drawn, not the one on screen
        blit(0, 0, w, h, 0, 0, w, h, GL_COLOR_BUFFER_BIT, GL_NEAREST);
    };
    // Draws with a program into a texture (0: the window), over the whole of it or only the tiles that want it.
    auto pass = [&](unsigned program, unsigned into, unsigned a, const char* second, unsigned b, const std::function<bool(int)>& wants, const std::function<void(unsigned)>& set = {}) {
        gl.BindFramebuffer(kFramebuffer, into ? s.fbo : 0);
        if (into) gl.FramebufferTexture2D(kFramebuffer, kColor0, GL_TEXTURE_2D, into, 0);
        glPushAttrib(GL_ALL_ATTRIB_BITS);
        glDisable(GL_DEPTH_TEST); glDepthMask(GL_FALSE); glDisable(GL_LIGHTING); glDisable(GL_CULL_FACE); glDisable(GL_STENCIL_TEST);
        glDisable(GL_ALPHA_TEST); glDisable(GL_SCISSOR_TEST); glDisable(GL_BLEND); glDisable(GL_DITHER);
        glColorMask(GL_TRUE, GL_TRUE, GL_TRUE, GL_TRUE);
        for (int k = 0; k < 6; ++k) glDisable(GL_CLIP_PLANE0 + k);
        glPolygonMode(GL_FRONT_AND_BACK, GL_FILL);
        if (program == s.addProgram) { glEnable(GL_BLEND); glBlendFunc(GL_ONE, GL_ONE); }
        glViewport(0, 0, into == s.tiles ? s.across : w, into == s.tiles ? s.down : h);
        gl.UseProgram(program);
        gl.Uniform1i(gl.GetUniformLocation(program, "a"), 0);
        if (second) gl.Uniform1i(gl.GetUniformLocation(program, second), 1);
        if (set) set(program);
        gl.ActiveTexture(0x84C1); glBindTexture(GL_TEXTURE_2D, second ? b : 0);
        gl.ActiveTexture(0x84C0); glBindTexture(GL_TEXTURE_2D, a);
        glBegin(GL_QUADS);
        auto box = [](double x0, double y0, double x1, double y1) { glVertex2d(x0, y0); glVertex2d(x1, y0); glVertex2d(x1, y1); glVertex2d(x0, y1); };
        if (!wants) box(-1, -1, 1, 1);
        else for (int y = 0; y < s.down; ++y) for (int x = 0; x < s.across; ++x) if (wants(y * s.across + x)) {
            const int from = x;
            while (x + 1 < s.across && wants(y * s.across + x + 1)) ++x;
            box(2.0 * from * kSmoothTile / w - 1, 2.0 * y * kSmoothTile / h - 1, 2.0 * (x + 1) * kSmoothTile / w - 1, 2.0 * (y + 1) * kSmoothTile / h - 1);
        }
        glEnd();
        gl.UseProgram(0);
        gl.ActiveTexture(0x84C1); glBindTexture(GL_TEXTURE_2D, 0);
        gl.ActiveTexture(0x84C0); glBindTexture(GL_TEXTURE_2D, 0);
        glPopAttrib();
    };
    auto value = [](unsigned program, const char* name, double v) { gl.Uniform1f(gl.GetUniformLocation(program, name), float(v)); };
    auto show = [&](bool soft, double ramp) { pass(s.showProgram, 0, s.plain, "sum", s.accum, {}, [&](unsigned p) { value(p, "ramp", ramp); value(p, "soft", soft ? 1 : 0); }); };

    struct Shift { double x, y, weight; int view; }; // in pixels; view: its number, or -1 to go into every pixel
    // Shifted views into the average, drawn inside a rectangle of tiles, and timed.
    auto addViews = [&](const Shift* shifts, int count, int x0, int y0, int x1, int y1) {
        const int tiles = (x1 - x0 + 1) * (y1 - y0 + 1);
        LARGE_INTEGER t0, t1, freq;
        QueryPerformanceCounter(&t0);
        const bool timed = !s.timing;
        if (timed) beginQuery(0x88BF, s.timer); // GL_TIME_ELAPSED
        for (int i = 0; i < count; ++i) {
            const Shift& v = shifts[i];
            g_viewJitter[0] = 2 * v.x / w;
            g_viewJitter[1] = 2 * v.y / h;
            gl.BindFramebuffer(kFramebuffer, 0);
            glScissor(x0 * kSmoothTile, y0 * kSmoothTile, (x1 - x0 + 1) * kSmoothTile, (y1 - y0 + 1) * kSmoothTile);
            glEnable(GL_SCISSOR_TEST);
            drawScene(w, h);
            g_viewJitter[0] = g_viewJitter[1] = 0;
            glEnable(GL_SCISSOR_TEST);
            resolve(s.frame);
            glDisable(GL_SCISSOR_TEST);
            pass(s.addProgram, s.accum, s.frame, "untils", s.until, v.view < 0 ? std::function<bool(int)>() : [&](int t) { return s.tileUntil[t] > v.view; },
                 [&](unsigned p) { value(p, "view", v.view); value(p, "weight", v.weight); });
        }
        if (timed) endQuery(0x88BF);
        QueryPerformanceCounter(&t1); QueryPerformanceFrequency(&freq);
        if (timed) { s.timing = true; s.timedViews = count; s.timedTiles = tiles; s.timedCpu = double(t1.QuadPart - t0.QuadPart) * 1000.0 / double(freq.QuadPart); }
        s.viewsDrawn += count; s.tilesDrawn += (long long)count * tiles;
    };
    auto readTiming = [&](bool wait) { // of the shifted views drawn before
        if (!s.timing) return;
        unsigned ns = 0, ready = 1;
        if (!wait) queryResult(s.timer, 0x8867, &ready); // GL_QUERY_RESULT_AVAILABLE
        if (!ready) return;
        queryResult(s.timer, 0x8866, &ns); // GL_QUERY_RESULT
        s.timing = false;
        s.costMs = std::max(ns * 1e-6, s.timedCpu) / s.timedViews;
        s.costTiles = s.timedTiles;
    };
    auto shiftOf = [](int k) { // the k-th of the finished look's shifts
        Shift v{kViewSmoothReach * (2 * halton(k, 2) - 1), kViewSmoothReach * (2 * halton(k, 3) - 1), 0, -1};
        v.weight = std::exp(-(v.x * v.x + v.y * v.y) / (2 * kViewSmoothSigma * kViewSmoothSigma));
        return v;
    };
    const auto everyPixel = [&](unsigned p) { value(p, "until", -1); };
    // A moving view, on its own: averaged over the views its level asks for if they fit in the frame's time, else over
    // three, else softened from the picture itself.
    auto showMoving = [&](int level) {
        readTiming(false);
        static std::vector<Shift> shifts;
        shifts.clear();
        static int fitted = 0; // how many went in last time: they stay until they clearly don't fit, so the look doesn't flicker
        auto fits = [&](int n) { return n * std::max(s.wholeMs > 0 ? s.wholeMs : 1.0, 0.05) <= g.smoothing.budget * (fitted >= n ? 1.3 : 1.0); };
        if (level >= 3 && fits(views)) for (int k = 1; k <= views; ++k) shifts.push_back(shiftOf(k));
        else if (level >= 2 && fits(3)) // evenly round the pixel's center, so the picture doesn't lean, as wide as the finished blur
            for (int k = 0; k < 3; ++k) shifts.push_back({0.8 * std::cos(2 * kPi * k / 3 + 0.3), 0.8 * std::sin(2 * kPi * k / 3 + 0.3), 0.556, -1});
        fitted = (int)shifts.size();
        double sum = 0;
        if (!shifts.empty()) {
            pass(s.startProgram, s.accum, s.plain, nullptr, 0, {}, everyPixel);
            addViews(shifts.data(), (int)shifts.size(), 0, 0, s.across - 1, s.down - 1);
            for (const Shift& v : shifts) sum += v.weight;
        }
        show(true, sum);
        gl.BindFramebuffer(kFramebuffer, 0);
    };

    glDisable(GL_SCISSOR_TEST);
    // Moving, or stopped for less than its pause: a slow drag has frames where the mouse hadn't crossed a pixel, and the
    // finished look coming and going there made the view seem to stick to some angles.
    const float pauses[3] = {g.smoothing.panPause, g.smoothing.turnPause, g.smoothing.zoomPause};
    if (s.movedAt >= 0 && now - s.movedAt < pauses[s.move]) {
        s.whole = false;
        if (const int level = viewSmoothMoving(s.move)) { resolve(s.plain); showMoving(level); }
        return;
    }
    if (!s.whole && s.movedAt >= 0) s.staysUntil = -1; // it stopped
    resolve(s.plain);
    if (s.whole && (slideX || slideY)) {
        auto by = [&](unsigned p) { value(p, "dx", slideX); value(p, "dy", slideY); };
        pass(s.slideProgram, s.frame, s.base, nullptr, 0, {}, by); std::swap(s.frame, s.base);
        pass(s.slideProgram, s.accum2, s.accum, nullptr, 0, {}, by); std::swap(s.accum2, s.accum);
        pass(s.slideProgram, s.until2, s.until, nullptr, 0, {}, by); std::swap(s.until2, s.until);
        const std::vector<int> was = s.tileUntil;
        const int tx = (int)std::floor(-double(slideX) / kSmoothTile), ty = (int)std::floor(-double(slideY) / kSmoothTile); // each tile's pixels came from up to four
        s.pending = 0;
        for (int y = 0; y < s.down; ++y) for (int x = 0; x < s.across; ++x) {
            int u = 0;
            for (int j = 0; j < 2; ++j) for (int i = 0; i < 2; ++i) if (const int a = x + tx + i, b = y + ty + j; a >= 0 && a < s.across && b >= 0 && b < s.down) u = std::max(u, was[size_t(b) * s.across + a]);
            s.tileUntil[size_t(y) * s.across + x] = u;
            s.pending += u > s.next;
        }
        s.slidAt = now;
    }
    if (!s.whole) {
        s.whole = true;
        s.next = 0;
        s.tileUntil.assign(size_t(s.across) * s.down, views);
        s.pending = (int)s.tileUntil.size();
        s.changedAt = -1; // a view that stopped is still, not changing
        pass(s.startProgram, s.accum, s.plain, nullptr, 0, {}, everyPixel);
        pass(s.startProgram, s.base, s.plain, nullptr, 0, {}, everyPixel);
        gl.BindFramebuffer(kFramebuffer, s.fbo);
        gl.FramebufferTexture2D(kFramebuffer, kColor0, GL_TEXTURE_2D, s.until, 0);
        glPushAttrib(GL_COLOR_BUFFER_BIT);
        glColorMask(GL_TRUE, GL_TRUE, GL_TRUE, GL_TRUE);
        glClearColor(float(views), 0, 0, 0); // floats aren't clamped into a float target, but this is the only clear that needs it
        glClear(GL_COLOR_BUFFER_BIT);
        glPopAttrib();
    } else {
        pass(s.tileProgram, s.tiles, s.plain, "b", s.base, {});
        static std::vector<unsigned char> seen;
        seen.resize(size_t(s.across) * s.down * 4);
        glPushClientAttrib(GL_CLIENT_PIXEL_STORE_BIT);
        glPixelStorei(GL_PACK_ALIGNMENT, 4); glPixelStorei(GL_PACK_ROW_LENGTH, 0);
        glReadBuffer(kColor0);
        glReadPixels(0, 0, s.across, s.down, GL_RGBA, GL_UNSIGNED_BYTE, seen.data()); // waits for this frame's drawing, which a view that isn't turning can afford
        glPopClientAttrib();
        int changed = 0;
        for (size_t i = 0; i < s.tileUntil.size(); ++i) changed += seen[i * 4] != 0;
        if ((slideX || slideY) && changed * 2 > (int)s.tileUntil.size()) { // over an HDRI or an image, which stay put, little of it slid
            s.whole = false; s.movedAt = now; s.move = 0;
            s.staysUntil = now + (g.showEnvironment || g.scene.imageOn ? 1e9 : 0.5); // else something else changed just then
            if (const int level = viewSmoothMoving(0)) showMoving(level);
            else gl.BindFramebuffer(kFramebuffer, 0);
            return;
        }
        changed = 0;
        for (size_t i = 0; i < s.tileUntil.size(); ++i) if (seen[i * 4]) { ++changed; if (s.tileUntil[i] <= s.next) ++s.pending; s.tileUntil[i] = s.next + views; }
        if (changed) {
            s.changedAt = now;
            const double until = s.next + views;
            auto wants = [&](int i) { return seen[size_t(i) * 4] != 0; };
            auto set = [&](unsigned p) { value(p, "until", until); };
            pass(s.untilProgram, s.until, s.plain, "b", s.base, wants, set);
            pass(s.startProgram, s.accum, s.plain, "untils", s.until, wants, set);
            pass(s.startProgram, s.base, s.plain, "untils", s.until, wants, set);
        }
    }
    readTiming(true);

    const bool sliding = s.slidAt >= 0 && now - s.slidAt < 0.15, changing = sliding || (s.changedAt >= 0 && now - s.changedAt < 0.15);
    const int level = viewSmoothLevel(changing, sliding);
    // What a pan uncovers is thin strips along two sides, and the rectangle round both is the whole view: they stay softened
    // until enough has gathered to be worth drawing it, or the pan stops.
    static bool gathered = false;
    const double share = double(s.pending) / std::max<size_t>(1, s.tileUntil.size());
    gathered = !sliding || level >= 3 || share > (gathered ? 0.04 : 0.15);
    if (level >= 2 && s.pending && gathered) {
        int x0 = s.across, y0 = s.down, x1 = -1, y1 = -1, most = 0;
        for (int y = 0; y < s.down; ++y) for (int x = 0; x < s.across; ++x) if (const int left = s.tileUntil[size_t(y) * s.across + x] - s.next; left > 0) {
            x0 = std::min(x0, x); x1 = std::max(x1, x); y0 = std::min(y0, y); y1 = std::max(y1, y); most = std::max(most, left);
        }
        // As many as fit in the time a frame may give. While things change, none if even one doesn't: the softened view
        // stands until they stop, so a heavy part's highlights and edits never slow down.
        const int tiles = (x1 - x0 + 1) * (y1 - y0 + 1);
        int count = std::min({most, changing && level == 2 ? 3 : 8, int(g.smoothing.budget / std::max(s.costMs, 0.05))});
        if (tiles > 2 * s.costTiles) count = std::min(count, 1); // not timed over this much yet
        if (count < 1 && !changing) count = 1;
        if (count > 0) {
            Shift shifts[8];
            for (int i = 0; i < count; ++i) { shifts[i] = shiftOf(1 + (s.next + i) % views); shifts[i].view = s.next + i; } // any run of as many views as there are takes each once
            addViews(shifts, count, x0, y0, x1, y1);
            s.next += count;
            s.pending = 0;
            for (int u : s.tileUntil) s.pending += u > s.next;
        }
    }
    static int rampViews = 0;
    static double ramp = 1; // all the shifted views' weight. The first few lean to one side, further off than the blur: the average takes over from 40 to 90%
    if (rampViews != views) {
        rampViews = views; ramp = 0;
        for (int k = 1; k <= views; ++k) ramp += shiftOf(k).weight;
    }
    show(level >= 1, ramp);
    gl.BindFramebuffer(kFramebuffer, 0);
}
