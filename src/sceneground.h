// The ground under the part: a faint floor, the part's shade on it and its mirror image. Part of app.cpp, included there
// before drawScene. It isn't in the part and can't be picked. See Design.md, "Scene".

const char* const kGroundSides[] = {"Bottom", "Top", "Front", "Back", "Left", "Right"};
const int kGroundDirections = 512; // the sky's directions the shade is gathered from

// Where the ground is: beside the shown part, on the side chosen, moved away by the offset.
struct Ground {
    bool on = false;
    int axis = 2; double sign = 1; // its normal, along a world axis, toward the part
    double at = 0;                 // on it, sign * p[axis] = at
    double lo[3] = {}, hi[3] = {}; // the part's box
    double size = 1;               // the box's longest side, which the offset and distances are shares of
    double height(const double* p) const { return sign * p[axis] - at; }
};
Ground groundNow() {
    static double lo[3], hi[3];
    static unsigned stamp = ~0u;
    static int display = -1;
    if (stamp != g.drawStamp || display != g.display) {
        stamp = g.drawStamp; display = g.display;
        for (int k = 0; k < 3; ++k) { lo[k] = 1e30; hi[k] = -1e30; }
        auto grow = [&](double p, int k) { lo[k] = std::min(lo[k], p); hi[k] = std::max(hi[k], p); };
        if (g.display == 0) { for (const CadVert& v : g.cad) if (!buildFaceOutOfSight(v.face)) for (int k = 0; k < 3; ++k) grow(v.p[k], k); }
        else for (size_t t = 0; t < g.mesh.idx.size() / 3; ++t)
            if (!meshFaceOutOfSight(g.mesh.triFace[t])) for (int c = 0; c < 3; ++c) for (int k = 0; k < 3; ++k) grow(g.mesh.verts[g.mesh.idx[t * 3 + c]].p[k], k);
    }
    Ground r;
    // Not in wireframe or with the UV checker, which are for reading the mesh, nor behind a sketch being drawn.
    if (!g.scene.ground || (g_sceneSync && !g_testGround) || lo[0] > hi[0] || noFaces() || g.display == 3 || !g.activeSketch.empty()) return r;
    r.on = true;
    static const struct { int axis; double sign; } sides[6] = {{2, 1}, {2, -1}, {1, 1}, {1, -1}, {0, 1}, {0, -1}};
    const auto& s = sides[std::clamp(g.scene.side, 0, 5)];
    r.axis = s.axis; r.sign = s.sign;
    r.size = 1e-9;
    for (int k = 0; k < 3; ++k) { r.lo[k] = lo[k]; r.hi[k] = hi[k]; r.size = std::max(r.size, hi[k] - lo[k]); }
    r.at = (r.sign > 0 ? lo[r.axis] : -hi[r.axis]) - r.size * g.scene.offset / 100;
    return r;
}
// How far the floor shows from under the part's middle.
double groundFloorReach(const Ground& r) {
    double across = 0;
    for (int k = 0; k < 3; ++k) if (k != r.axis) across += (r.hi[k] - r.lo[k]) * (r.hi[k] - r.lo[k]);
    return std::sqrt(across) / 2 + 2 * r.size;
}
const double kGroundBlur = 0.03; // the mirror image spreads by this much of its height: a satin floor, sharp where it touches

// The shade: how much of the sky the part hides from each spot of the ground, as a texture. Each of the sky's directions
// presses the part flat along it, and what's covered is added up. It's worked out again only when the part or the ground
// moves, over a few frames, so turning the view costs nothing.
struct GroundShade {
    unsigned fbo = 0, tex = 0, depth = 0, program = 0;
    bool tried = false;
    std::string key;
    int done = 0;               // directions so far
    double lo[2] = {}, size = 1; // the square of ground it covers, on the two other axes
} g_groundShade;
const int kShadePx = 1024;
const char* const kShadeVertex = R"(#version 130
uniform vec3 n, sky, u, v; uniform float at, size; uniform vec2 lo;
void main() {
    vec3 p = gl_Vertex.xyz - sky * ((dot(n, gl_Vertex.xyz) - at) / dot(n, sky));
    gl_ClipVertex = gl_ModelViewMatrix * gl_Vertex;
    gl_Position = vec4((vec2(dot(u, p), dot(v, p)) - lo) / size * 2.0 - 1.0, 0.0, 1.0);
})";
const char* const kShadeFragment = R"(#version 130
uniform float much;
void main() { gl_FragColor = vec4(much); })";
void groundAxes(const Ground& r, int& a, int& b) { a = (r.axis + 1) % 3; b = (r.axis + 2) % 3; }
void groundUniformAxis(int where, int axis, double sign = 1) { gl.Uniform3f(where, axis == 0 ? (float)sign : 0, axis == 1 ? (float)sign : 0, axis == 2 ? (float)sign : 0); }
// The ground's clip plane: what's under it casts nothing and isn't mirrored. Wants the matrices the part is drawn with.
void groundClip(const Ground& r) {
    GLdouble eq[4] = {0, 0, 0, -r.at + 1e-6 * r.size};
    eq[r.axis] = r.sign;
    glClipPlane(GL_CLIP_PLANE5, eq);
    glEnable(GL_CLIP_PLANE5);
}
bool groundShadeUpdate(const Ground& r, const std::string& previewing) {
    GroundShade& s = g_groundShade;
    if (!gpuHasFramebuffers() || !g_gpu.vbo) return false;
    const unsigned kFramebuffer = 0x8D40, kRenderbuffer = 0x8D41;
    if (!s.tried) {
        s.tried = true;
        std::string log;
        s.program = gpuProgram(kShadeVertex, kShadeFragment, &log);
        if (!s.program) { logLine("error", "GPU: the ground's shade shader didn't compile: " + log); return false; }
        gl.GenFramebuffers(1, &s.fbo);
        glGenTextures(1, &s.tex);
        glBindTexture(GL_TEXTURE_2D, s.tex);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, 0x812F); glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, 0x812F);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_LINEAR); glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_LINEAR);
        glTexImage2D(GL_TEXTURE_2D, 0, 0x881A, kShadePx, kShadePx, 0, GL_RGBA, GL_FLOAT, nullptr); // GL_RGBA16F
        glBindTexture(GL_TEXTURE_2D, 0);
        gl.GenRenderbuffers(1, &s.depth);
        gl.BindRenderbuffer(kRenderbuffer, s.depth);
        gl.RenderbufferStorage(kRenderbuffer, 0x81A6, kShadePx, kShadePx);
        gl.BindRenderbuffer(kRenderbuffer, 0);
    }
    if (!s.program) return false;
    int a, b;
    groundAxes(r, a, b);
    std::string key = previewing + "\n" + std::to_string(g.scene.side);
    auto add = [&key](const void* p, size_t n) { key.append(static_cast<const char*>(p), n); };
    add(&g.drawStamp, sizeof g.drawStamp); add(&g.display, sizeof g.display); add(&r.at, sizeof r.at);
    for (const SectionCut& c : g_cuts) { add(c.n, sizeof c.n); add(&c.d, sizeof c.d); }
    const bool fresh = key != s.key;
    if (fresh) {
        s.key = key; s.done = 0;
        // Room all round for the shade to thin out, the part's own size wide.
        s.size = std::max(r.hi[a] - r.lo[a], r.hi[b] - r.lo[b]) + 2 * r.size;
        s.lo[0] = (r.lo[a] + r.hi[a] - s.size) / 2; s.lo[1] = (r.lo[b] + r.hi[b] - s.size) / 2;
    }
    if (s.done >= kGroundDirections) return true;
    int bound = 0;
    glGetIntegerv(0x8CA6, &bound); // the framebuffer drawn into now
    glPushAttrib(GL_ALL_ATTRIB_BITS);
    gl.BindFramebuffer(kFramebuffer, s.fbo);
    gl.FramebufferTexture2D(kFramebuffer, 0x8CE0, GL_TEXTURE_2D, s.tex, 0);
    gl.FramebufferRenderbuffer(kFramebuffer, 0x8D00, kRenderbuffer, s.depth);
    if (gl.CheckFramebufferStatus(kFramebuffer) != 0x8CD5) { gl.BindFramebuffer(kFramebuffer, bound); glPopAttrib(); return false; }
    glViewport(0, 0, kShadePx, kShadePx);
    glDisable(GL_SCISSOR_TEST); glDisable(GL_LIGHTING); glDisable(GL_CULL_FACE); glDisable(GL_POLYGON_OFFSET_FILL); glDisable(0x809D); // GL_MULTISAMPLE
    glColorMask(GL_TRUE, GL_TRUE, GL_TRUE, GL_TRUE);
    glDepthMask(GL_TRUE);
    if (fresh) { glClearColor(0, 0, 0, 0); glClearDepth(1); glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT); }
    glMatrixMode(GL_MODELVIEW); glPushMatrix(); glLoadIdentity();
    sectionClip(true); // the shade of what the section view keeps
    groundClip(r);
    glEnable(GL_BLEND); glBlendFunc(GL_ONE, GL_ONE);
    glEnable(GL_DEPTH_TEST); glDepthFunc(GL_LESS);
    gl.UseProgram(s.program);
    auto at = [&](const char* name) { return gl.GetUniformLocation(s.program, name); };
    groundUniformAxis(at("n"), r.axis, r.sign); groundUniformAxis(at("u"), a); groundUniformAxis(at("v"), b);
    gl.Uniform1f(at("at"), (float)r.at); gl.Uniform1f(at("size"), (float)s.size); gl.Uniform2f(at("lo"), (float)s.lo[0], (float)s.lo[1]);
    // A heavy part takes fewer directions a frame, so none stalls; the first frame has enough to look right already.
    const int verts = std::max(1, g_gpu.opaque + g_gpu.clear), now = std::clamp((fresh ? 12000000 : 6000000) / verts, 4, 64);
    for (int i = 0; i < now && s.done < kGroundDirections; ++i, ++s.done) {
        // Cosine weighted, as light from an even sky counts, and spread so any first few are spread evenly too.
        const double e1 = halton(s.done + 1, 2), e2 = halton(s.done + 1, 3); // on no lattice, which streaked a floating part's shade
        const double rr = std::sqrt(e1 * 0.995), phi = 2 * kPi * e2;
        double sky[3];
        sky[a] = rr * std::cos(phi); sky[b] = rr * std::sin(phi); sky[r.axis] = r.sign * std::sqrt(1 - rr * rr);
        gl.Uniform3f(at("sky"), (float)sky[0], (float)sky[1], (float)sky[2]);
        // Each direction a little nearer than the last, all of it at one depth: a spot counts once however many faces
        // cover it, and the depth never needs clearing.
        const double depth = 1 - (s.done + 1.0) / (kGroundDirections + 1);
        glDepthRange(depth, depth);
        gl.Uniform1f(at("much"), 1.0f);
        gpuDrawPart(0, false);
        gl.Uniform1f(at("much"), 0.25f); // glass lets most of it through; quarters add up exactly in half floats
        gpuDrawPart(1, false);
    }
    gl.UseProgram(0);
    glPopMatrix();
    gl.BindFramebuffer(kFramebuffer, bound);
    glPopAttrib(); // the clip planes too, as they were
    if (s.done < kGroundDirections) g_previewFrame = ImGui::GetFrameCount();
    return true;
}

// The part seen in the ground: drawn mirrored through it, from the same camera, into a picture of its own with its
// depth, which gives each spot's height back.
struct GroundMirror { unsigned fbo = 0, color = 0, depth = 0; int w = 0, h = 0; } g_groundMirror;
void groundReflection(const Ground& r, double m[16]) { // column-major, p mirrored through the ground
    for (int i = 0; i < 16; ++i) m[i] = i % 5 == 0;
    m[r.axis * 5] = -1;
    m[12 + r.axis] = 2 * r.at * r.sign;
}
bool groundMirrorDraw(const Ground& r, int w, int h, bool shaded) {
    GroundMirror& s = g_groundMirror;
    if (!gpuHasFramebuffers()) return false;
    const unsigned kFramebuffer = 0x8D40;
    const bool nodes = shaded && g_gpu.nodeProgram; // costly per pixel: a quarter of them, which the floor's blur hides
    if (nodes) { w = std::max(1, w / 2); h = std::max(1, h / 2); }
    if (!s.fbo) { gl.GenFramebuffers(1, &s.fbo); glGenTextures(1, &s.color); glGenTextures(1, &s.depth); }
    if (s.w != w || s.h != h) {
        s.w = w; s.h = h;
        for (unsigned t : {s.color, s.depth}) {
            const bool color = t == s.color;
            glBindTexture(GL_TEXTURE_2D, t);
            glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, 0x812F); glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, 0x812F);
            glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, color ? GL_LINEAR : GL_NEAREST); glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, color ? GL_LINEAR : GL_NEAREST);
            if (color) glTexImage2D(GL_TEXTURE_2D, 0, GL_RGBA8, w, h, 0, GL_RGBA, GL_UNSIGNED_BYTE, nullptr);
            else glTexImage2D(GL_TEXTURE_2D, 0, 0x81A6, w, h, 0, GL_DEPTH_COMPONENT, GL_UNSIGNED_INT, nullptr); // 24 bits
        }
        glBindTexture(GL_TEXTURE_2D, 0);
    }
    int bound = 0;
    glGetIntegerv(0x8CA6, &bound);
    glPushAttrib(GL_ALL_ATTRIB_BITS);
    gl.BindFramebuffer(kFramebuffer, s.fbo);
    gl.FramebufferTexture2D(kFramebuffer, 0x8CE0, GL_TEXTURE_2D, s.color, 0);
    gl.FramebufferTexture2D(kFramebuffer, 0x8D00, GL_TEXTURE_2D, s.depth, 0);
    const bool whole = gl.CheckFramebufferStatus(kFramebuffer) == 0x8CD5;
    if (whole) {
        glViewport(0, 0, w, h);
        glDisable(GL_SCISSOR_TEST); glDisable(GL_BLEND);
        glClearColor(0, 0, 0, 0); glClearDepth(1);
        glDepthMask(GL_TRUE);
        glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);
        double mirror[16], was[16];
        groundReflection(r, mirror);
        glMatrixMode(GL_MODELVIEW); glPushMatrix(); glMultMatrixd(mirror);
        std::memcpy(was, g.mv, sizeof was);
        glGetDoublev(GL_MODELVIEW_MATRIX, g.mv); // the shader's way back to the world, so what the part reflects is right too
        glFrontFace(GL_CW); // mirrored, triangles turn the other way
        groundClip(r);
        glEnable(GL_DEPTH_TEST); glDepthFunc(GL_LESS);
        if (nodes) {
            glColorMask(GL_FALSE, GL_FALSE, GL_FALSE, GL_FALSE);
            g_partDepthOnly = true; gpuDrawPart(0, true); g_partDepthOnly = false;
            glColorMask(GL_TRUE, GL_TRUE, GL_TRUE, GL_TRUE);
            glDepthFunc(GL_LEQUAL);
        }
        gpuDrawPart(0, shaded);
        if (g_gpu.clear > 0) {
            glDepthFunc(GL_LESS);
            glEnable(GL_BLEND); glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA);
            gpuDrawPart(1, false);
        }
        std::memcpy(g.mv, was, sizeof was);
        glMatrixMode(GL_MODELVIEW); glPopMatrix();
    }
    gl.BindFramebuffer(kFramebuffer, bound);
    glPopAttrib();
    return whole;
}
bool invertMatrix(const double m[16], double out[16]) {
    double a[4][8] = {};
    for (int r = 0; r < 4; ++r) { for (int c = 0; c < 4; ++c) a[r][c] = m[c * 4 + r]; a[r][4 + r] = 1; }
    for (int c = 0; c < 4; ++c) {
        int best = c;
        for (int r = c + 1; r < 4; ++r) if (std::abs(a[r][c]) > std::abs(a[best][c])) best = r;
        if (std::abs(a[best][c]) < 1e-300) return false;
        std::swap(a[c], a[best]);
        const double k = 1 / a[c][c];
        for (double& v : a[c]) v *= k;
        for (int r = 0; r < 4; ++r) if (r != c) { const double f = a[r][c]; for (int i = 0; i < 8; ++i) a[r][i] -= f * a[c][i]; }
    }
    for (int r = 0; r < 4; ++r) for (int c = 0; c < 4; ++c) out[c * 4 + r] = a[r][4 + c];
    return true;
}

const char* const kGroundVertex = R"(#version 130
uniform vec3 center; // positions are measured from here, so floats hold them well
out vec3 vP;
void main() { vP = gl_Vertex.xyz - center; gl_Position = gl_ModelViewProjectionMatrix * gl_Vertex; })";
const char* const kGroundFragment = R"(#version 130
in vec3 vP;
uniform vec3 n, u, v, eye, away; uniform float ortho;    // eye from the center; away: toward the eye, in orthographic
uniform float floorMuch, floorReach, shadeMuch, shadeCount, mirrorMuch, mirrorReach, mirrorBlur, shadeSize;
uniform vec2 shadeLo, screen;                            // the shade's corner from the center; the view's pixels
uniform sampler2D shade, mirrored, mirroredDepth; uniform mat4 back; // back: from the screen to points from the center
float heightAt(vec2 at) { // of the part's point seen mirrored there; below 0: none
    float d = texture(mirroredDepth, at).r;
    if (d >= 1.0) return -1.0;
    vec4 q = back * vec4(vec3(at, d) * 2.0 - 1.0, 1.0);
    return max(-dot(n, q.xyz / q.w), 0.0);
}
void main() {
    vec3 toEye = ortho > 0.5 ? away : normalize(eye - vP);
    float seen = smoothstep(0.0, 0.06, dot(n, toEye)); // gone before it's seen edge on
    float F = floorMuch * (1.0 - smoothstep(0.2, 1.0, length(vP) / floorReach)) * seen;
    vec2 s = (vec2(dot(u, vP), dot(v, vP)) - shadeLo) / shadeSize;
    float S = 0.0;
    if (shadeMuch > 0.0 && all(greaterThan(s, vec2(0.0))) && all(lessThan(s, vec2(1.0)))) {
        vec2 rim = min(s, 1.0 - s);
        S = shadeMuch * min(texture(shade, s).r / shadeCount, 1.0) * smoothstep(0.0, 0.18, min(rim.x, rim.y)) * seen;
    }
    vec3 M = vec3(0.0); float R = 0.0;
    if (mirrorMuch > 0.0) {
        // How high the part's points mirrored around here are, on average: the image spreads and fades with it.
        vec2 at = gl_FragCoord.xy / screen;
        float pixel = max(min(length(dFdx(vP)), length(dFdy(vP))), 1e-12), most = clamp(mirrorBlur * mirrorReach / pixel, 0.0, 20.0);
        float h = heightAt(at), sum = max(h, 0.0), count = h >= 0.0 ? 1.0 : 0.0;
        for (int i = 0; i < 12; ++i) {
            float a = float(i) * 2.399963, r = most * sqrt((float(i) + 0.5) / 12.0);
            float hi = heightAt(at + vec2(cos(a), sin(a)) * r / screen);
            if (hi >= 0.0 && mirrorBlur * hi / pixel >= r * 0.5) { sum += hi; count += 1.0; } // only if its own spread reaches here
        }
        if (count > 0.0) {
            h = sum / count;
            float wide = min(mirrorBlur * h / pixel, 20.0);
            vec4 all4 = texture(mirrored, at);
            float weight = 1.0;
            if (wide > 0.6) for (int i = 0; i < 24; ++i) {
                float a = float(i) * 2.399963, r = wide * sqrt((float(i) + 0.5) / 24.0);
                all4 += texture(mirrored, at + vec2(cos(a), sin(a)) * r / screen);
                weight += 1.0;
            }
            all4 /= weight;
            float k = clamp(1.0 - h / mirrorReach, 0.0, 1.0);
            R = mirrorMuch * k * k * seen * all4.a;
            M = all4.rgb / max(all4.a, 1e-4);
        }
    }
    // The floor, then the shade over it, then the mirror image over both; colors already times how solid they are.
    float keep = (1.0 - F) * (1.0 - S) * (1.0 - R);
    if (keep > 0.9999) discard;
    float grain = fract(52.9829189 * fract(dot(gl_FragCoord.xy, vec2(0.06711056, 0.00583715)))) - 0.5;
    gl_FragColor = vec4(vec3(F * (1.0 - S) * (1.0 - R)) + M * R, 1.0 - keep) + grain / 255.0;
})";
// Draws it over the opaque part's frame, behind what stands on it; writes no depth, so nothing hides behind it.
void drawGround(int w, int h, bool shaded, const std::string& previewing) {
    const Ground r = groundNow();
    if (!r.on || !gpuReady() || !g_gpu.vbo) return;
    double eye[3];
    g.cam.eye(eye);
    // Seen from behind there's none, so it never hides the part.
    if (g.ortho ? r.sign * g.cam.back[r.axis] <= 0 : r.height(eye) <= 0) return;
    static unsigned program = 0;
    static bool tried = false;
    if (!tried) {
        tried = true;
        std::string log;
        program = gpuProgram(kGroundVertex, kGroundFragment, &log);
        if (!program) logLine("error", "GPU: the ground's shader didn't compile: " + log);
    }
    if (!program) return;
    const SceneLook& look = g.scene;
    const bool shade = look.shadow && look.shadowStrength > 0 && groundShadeUpdate(r, previewing);
    // Cut open by the section view the part has no caps in its mirror image, so there's none.
    const bool mirror = look.reflect && look.reflectStrength > 0 && look.reflectReach > 0 && g_cuts.empty() && groundMirrorDraw(r, w, h, shaded);
    int a, b;
    groundAxes(r, a, b);
    double center[3];
    for (int k = 0; k < 3; ++k) center[k] = (r.lo[k] + r.hi[k]) / 2;
    center[r.axis] = r.at * r.sign;
    // From the screen back to points from the center: the matrices as they are now, shifted view included.
    double pr[16], full[16] = {}, back[16];
    glGetDoublev(GL_PROJECTION_MATRIX, pr);
    double mv[16];
    std::memcpy(mv, g.mv, sizeof mv);
    for (int i = 0; i < 3; ++i) mv[12 + i] += mv[i] * center[0] + mv[4 + i] * center[1] + mv[8 + i] * center[2];
    for (int c = 0; c < 4; ++c) for (int q = 0; q < 4; ++q) for (int k = 0; k < 4; ++k) full[c * 4 + q] += pr[k * 4 + q] * mv[c * 4 + k];
    if (!invertMatrix(full, back)) return;
    float backF[16];
    for (int i = 0; i < 16; ++i) backF[i] = (float)back[i];
    glPushAttrib(GL_ALL_ATTRIB_BITS);
    sectionClip(false);
    glDisable(GL_LIGHTING); glDisable(GL_CULL_FACE);
    glEnable(GL_DEPTH_TEST); glDepthFunc(GL_LESS); glDepthMask(GL_FALSE);
    glEnable(GL_POLYGON_OFFSET_FILL); glPolygonOffset(2, 2); // behind a face lying right on it, which is itself moved back by 1
    glEnable(GL_BLEND); glBlendFunc(GL_ONE, GL_ONE_MINUS_SRC_ALPHA);
    gl.UseProgram(program);
    auto at = [&](const char* name) { return gl.GetUniformLocation(program, name); };
    gl.Uniform3f(at("center"), (float)center[0], (float)center[1], (float)center[2]);
    groundUniformAxis(at("n"), r.axis, r.sign); groundUniformAxis(at("u"), a); groundUniformAxis(at("v"), b);
    gl.Uniform3f(at("eye"), float(eye[0] - center[0]), float(eye[1] - center[1]), float(eye[2] - center[2]));
    gl.Uniform3f(at("away"), (float)g.cam.back[0], (float)g.cam.back[1], (float)g.cam.back[2]);
    gl.Uniform1f(at("ortho"), g.ortho ? 1.0f : 0.0f);
    gl.Uniform1f(at("floorMuch"), float(look.floor / 100)); gl.Uniform1f(at("floorReach"), (float)groundFloorReach(r));
    gl.Uniform1f(at("shadeMuch"), shade ? float(look.shadowStrength / 100) : 0.0f); gl.Uniform1f(at("shadeCount"), (float)std::max(1, g_groundShade.done));
    gl.Uniform1f(at("shadeSize"), (float)g_groundShade.size); gl.Uniform2f(at("shadeLo"), float(g_groundShade.lo[0] - center[a]), float(g_groundShade.lo[1] - center[b]));
    gl.Uniform1f(at("mirrorMuch"), mirror ? float(look.reflectStrength / 100) : 0.0f);
    gl.Uniform1f(at("mirrorReach"), float(r.size * std::max(1.0, look.reflectReach) / 100)); gl.Uniform1f(at("mirrorBlur"), (float)kGroundBlur);
    gl.Uniform2f(at("screen"), (float)w, (float)h);
    gl.UniformMatrix4fv(at("back"), 1, 0, backF);
    const std::pair<const char*, unsigned> textures[3] = {{"shade", g_groundShade.tex}, {"mirrored", g_groundMirror.color}, {"mirroredDepth", g_groundMirror.depth}};
    for (int i = 0; i < 3; ++i) { gl.ActiveTexture(0x84C0 + i); glBindTexture(GL_TEXTURE_2D, textures[i].second); gl.Uniform1i(at(textures[i].first), i); }
    // Wide enough for whatever is mirrored at a low angle; past the reach of all three, nothing is drawn anyway.
    const double wide = groundFloorReach(r) + 12 * r.size;
    glBegin(GL_QUADS);
    for (int i = 0; i < 4; ++i) {
        double p[3] = {center[0], center[1], center[2]};
        p[a] += i == 1 || i == 2 ? wide : -wide; p[b] += i >= 2 ? wide : -wide;
        glVertex3dv(p);
    }
    glEnd();
    gl.UseProgram(0);
    for (int i = 2; i >= 0; --i) { gl.ActiveTexture(0x84C0 + i); glBindTexture(GL_TEXTURE_2D, 0); }
    glPopAttrib();
}
// The same for the Rendered view, which traces the shade and the mirror image instead.
TraceGround tracedGround(bool overEnvironment) {
    TraceGround t;
    const Ground r = groundNow();
    if (!r.on) return t;
    const SceneLook& look = g.scene;
    t.on = 1;
    for (int k = 0; k < 3; ++k) { t.n[k] = k == r.axis ? (float)r.sign : 0.0f; t.center[k] = float((r.lo[k] + r.hi[k]) / 2); }
    t.at = (float)r.at; t.center[r.axis] = float(r.at * r.sign);
    t.floor = float(look.floor / 100); t.floorReach = (float)groundFloorReach(r);
    t.shadow = look.shadow ? float(look.shadowStrength / 100) : 0.0f; t.shadowReach = t.floorReach;
    t.reflect = look.reflect && look.reflectReach > 0 ? float(look.reflectStrength / 100) : 0.0f; t.reflectReach = float(r.size * std::max(1.0, look.reflectReach) / 100);
    t.blur = (float)kGroundBlur;
    t.white = (overEnvironment ? 1.0f : 6.0f) / std::max(g_gpu.exposure, 1e-4f); // white once displayed
    return t;
}
