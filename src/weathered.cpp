// The weathered materials' node graphs: rust, leaking rust, scratched metal and paint, old wood bare and painted.
// Built with Maker below, part by part: each part becomes a titled frame. See Design.md, "Weathered materials".
#include "shading.h"

namespace anvil {
namespace {
// A value going into a node's input: another node's output, or a plain number or color.
struct Sig {
    int id = 0;
    const char* out = "";
    float v[3] = {0, 0, 0};
    Sig(float x) : v{x, x, x} {}
    Sig(double x) : Sig((float)x) {}
    Sig(int x) : Sig((float)x) {}
    Sig(float r, float g, float b) : v{r, g, b} {}
    Sig(int node, const char* socket) : id(node), out(socket) {}
};
using Stops = std::vector<std::array<float, 4>>;
enum { Add, Subtract, Multiply, Divide, Power, Minimum, Maximum, Absolute = 10, Sine = 13 }; // Math's options
enum { Mix, MultiplyColor, Lighten = 6 };                                                     // Mix Color's

struct Maker {
    ShaderGraph g;
    std::vector<ShaderPart> parts;
    Sig size = 1, at = 1; // the Size value, and the position divided by it

    // The nodes made from here on are this part of the graph.
    void part(const char* title, const char* text) { parts.push_back({title, text, {}}); }
    int node(const char* type, const std::vector<std::pair<const char*, Sig>>& in = {}, int option = 0) {
        const int id = addShaderNode(g, type, 0, 0);
        if (!parts.empty()) parts.back().nodes.push_back(id);
        findShaderNode(g, id)->option = option;
        for (const auto& [name, s] : in) {
            // A link refused leaves a value by a name no input has, which the tests look for.
            if (!s.id) findShaderNode(g, id)->values[name] = {s.v[0], s.v[1], s.v[2]};
            else if (!linkShaderNodes(g, s.id, s.out, id, name, nullptr)) findShaderNode(g, id)->values[std::string("refused: ") + name] = {0, 0, 0};
        }
        return id;
    }
    Sig math(int op, Sig a, Sig b = 0) { return {node("math", {{"A", a}, {"B", b}}, op), "Value"}; }
    Sig range(Sig x, float lo, float hi, float to0 = 0, float to1 = 1) {
        return {node("maprange", {{"Value", x}, {"From Min", lo}, {"From Max", hi}, {"To Min", to0}, {"To Max", to1}}), "Result"};
    }
    Sig ramp(Sig x, const Stops& stops) {
        const int id = node("ramp", {{"Fac", x}});
        findShaderNode(g, id)->stops = stops;
        return {id, "Color"};
    }
    Sig mix(int op, Sig fac, Sig a, Sig b) { return {node("mixcolor", {{"Fac", fac}, {"A", a}, {"B", b}}, op), "Color"}; }
    Sig noise(Sig p, float scale, float detail, float rough, float distortion = 0) {
        return {node("noise", {{"Vector", p}, {"Scale", scale}, {"Detail", detail}, {"Roughness", rough}, {"Distortion", distortion}}), "Fac"};
    }
    Sig stretch(Sig p, float x, float y, float z) { return {node("mapping", {{"Vector", p}, {"Scale", Sig(x, y, z)}}), "Vector"}; }
    Sig sized(float v) { return math(Multiply, v, size); }
    void start() {
        part("Size", "Scales everything below. 1 is real size, in mm.");
        size = {node("value", {{"Value", 1}}), "Value"};
        const Sig inverse = math(Divide, 1, size);
        at = {node("vectormath", {{"A", Sig(node("texcoord"), "Object")}, {"Scale", inverse}}, 4), "Vector"};
    }
    Sig bump(Sig height, float mm) { return {node("bump", {{"Height", height}, {"Distance", sized(mm)}}), "Normal"}; }
    ShaderGraph finish(Sig color, Sig metal, Sig rough, Sig normal, float specular = 0.5f) {
        const int b = node("principled", {{"Base Color", color}, {"Metallic", metal}, {"Roughness", rough}, {"Specular", specular}, {"Normal", normal}});
        const int out = node("output", {{"Surface", Sig(b, "BSDF")}});
        std::erase_if(parts.back().nodes, [&](int id) { return id == b || id == out; });
        frameShaderParts(g, parts);
        return std::move(g);
    }
};

// Rust's own surface, shared by both rusts: its color, its relief.
struct Rust { Sig color, relief; };
Rust rust(Maker& m) {
    m.part("Rust", "Three sizes of mottling make one tone, from near black to bright orange.\nDarker crusts of old rust stand proud of it, and small pits go in.");
    const Sig broad = m.noise(m.at, 0.0065f, 5, 0.62f, 0.6f), mid = m.noise(m.at, 0.055f, 6, 0.7f, 0.6f), fine = m.noise(m.at, 0.5f, 3, 0.7f);
    const Sig tone = m.math(Add, m.math(Add, m.math(Multiply, broad, 0.5f), m.math(Multiply, mid, 0.35f)), m.math(Multiply, fine, 0.15f));
    const Sig rusty = m.ramp(tone, {{0.37f, 0.03f, 0.013f, 0.009f}, {0.45f, 0.1f, 0.032f, 0.013f}, {0.52f, 0.215f, 0.066f, 0.018f}, {0.58f, 0.38f, 0.125f, 0.028f}, {0.66f, 0.56f, 0.24f, 0.07f}});
    const Sig crust = m.range(m.noise(m.at, 0.022f, 7, 0.68f, 0.8f), 0.52f, 0.55f);
    const Sig crusted = m.mix(MultiplyColor, m.math(Multiply, crust, 0.8f), rusty, Sig(0.34f, 0.28f, 0.3f));
    const int cells = m.node("voronoi", {{"Vector", m.at}, {"Scale", 0.12f}});
    const Sig pit = m.range(m.math(Subtract, m.math(Multiply, Sig(m.node("separatergb", {{"Color", Sig(cells, "Color")}}), "R"), 0.36f), Sig(cells, "Distance")), 0, 0.12f);
    const Sig color = m.mix(MultiplyColor, pit, crusted, Sig(0.3f, 0.22f, 0.2f));
    const Sig relief = m.math(Subtract, m.math(Add, m.math(Add, m.math(Multiply, mid, 1.5f), m.math(Multiply, fine, 0.8f)), m.math(Multiply, crust, 0.45f)), m.math(Multiply, pit, 0.6f));
    return {color, relief};
}
// Scratches in two sizes. A slow noise gathers the fine ones, so some areas are rubbed and others nearly clean.
struct Scratched { Sig fine, deep; };
Scratched scratches(Maker& m, float fineAmount, float deepAmount) {
    m.part("Scratches", "Fine ones gathered where things rub, and long deep ones broken up along their way.");
    const int hair = m.node("scratches", {{"Vector", m.at}, {"Length", 70}, {"Width", 0.8f}, {"Amount", fineAmount}});
    const int cut = m.node("scratches", {{"Vector", m.at}, {"Length", 260}, {"Width", 3.2f}, {"Amount", deepAmount}});
    const Sig where = m.noise(m.at, 0.007f, 3, 0.6f), broken = m.noise(m.at, 0.09f, 3, 0.65f);
    return {m.math(Multiply, Sig(hair, "Fac"), m.range(where, 0.36f, 0.52f, 0.25f, 1)), m.math(Multiply, Sig(cut, "Fac"), m.range(broken, 0.38f, 0.52f, 0.2f, 1))};
}
// The wasteland's pale dust, settled on what faces up and in corners: the last coat of the metals.
struct Dusted { Sig color, dust; };
Dusted dust(Maker& m, Sig color, Sig concave) {
    m.part("Dust", "Pale dirt settled on faces that look up, and in inside corners.\nMap Range's To Max is how much.");
    const Sig up = {m.node("separatexyz", {{"Vector", Sig(m.node("texcoord"), "Normal")}}), "Z"};
    const Sig lies = m.math(Maximum, m.range(up, 0.35f, 1, 0, 0.75f), m.math(Multiply, concave, 0.6f));
    const Sig dust = m.math(Multiply, lies, m.range(m.noise(m.at, 0.016f, 6, 0.68f, 0.5f), 0.38f, 0.64f));
    return {m.mix(Mix, dust, color, Sig(0.25f, 0.195f, 0.135f)), dust};
}
// Where a coat of paint is, and its broken edge: `level` over `edge` is painted. Over `width` before it ends the paint lifts
// into a lip (a slope, so Bump sees it), then drops; beside it, what lies under is in its shade.
struct Coat { Sig on, off, lip, shade; };
Coat coat(Maker& m, Sig level, float edge, float width) {
    const Sig on = m.range(level, edge, edge + 0.004f), off = m.range(on, 0, 1, 1, 0);
    return {on, off, m.math(Multiply, on, m.math(Power, m.range(level, edge, edge + width, 1, 0), 1.5f)), m.math(Multiply, off, m.range(level, edge - width, edge))};
}
// The board both woods are made of.
struct Wood { Sig bent, fiber, knot, crack, relief, color, convex; };
Wood wood(Maker& m) {
    m.part("Its own board", "Each piece reads another place of the wood, by its random number, so no two planks match.");
    const Sig random = {m.node("objectinfo"), "Random"};
    const Sig away = {m.node("combinexyz", {{"X", m.math(Multiply, random, 7919)}, {"Y", m.math(Multiply, random, 5417)}, {"Z", m.math(Multiply, random, 3571)}}), "Vector"};
    const Sig board = {m.node("vectormath", {{"A", m.at}, {"B", away}}, Add), "Vector"};
    m.part("Knots", "Their outlines bend the coordinates everything below is drawn in, so the grain wraps round them.\nAmount: how many.");
    const int knots = m.node("knots", {{"Vector", board}, {"Spacing", 120}, {"Size", 26}, {"Amount", 0.75f}});
    m.part("Waves", "The grain wanders: one long slow drift, and tighter bends in a few places only, so most of the board runs nearly straight.\nThe first Vector Math's Scale, and the Multiply, are how far, in mm.");
    auto sway = [&](Sig from, Sig where, Sig mm) {
        const Sig centered = {m.node("vectormath", {{"A", Sig(m.node("noise", {{"Vector", where}, {"Scale", 1}, {"Detail", 2}, {"Roughness", 0.4f}}), "Color")}, {"B", Sig(0.5f, 0.5f, 0.5f)}}, Subtract), "Vector"};
        const Sig push = {m.node("vectormath", {{"A", centered}, {"Scale", mm}}, 4), "Vector"};
        return Sig(m.node("vectormath", {{"A", from}, {"B", push}}, Add), "Vector");
    };
    const Sig slow = sway(Sig(knots, "Vector"), m.stretch(Sig(knots, "Vector"), 0.0019f, 0.0045f, 0.0045f), 48);
    const Sig places = m.range(m.noise(m.stretch(slow, 0.0032f, 0.012f, 0.012f), 1, 2, 0.5f), 0.5f, 0.72f);
    const Sig bent = sway(slow, m.stretch(slow, 0.0085f, 0.019f, 0.019f), m.math(Multiply, places, 17));
    // Growth rings cut lengthwise: rings round a heart outside the board, hardly changing along it.
    m.part("Grain", "Growth rings cut lengthwise, and two sizes of fibers, all stretched along the board.");
    const int lie = m.node("mapping", {{"Vector", bent}, {"Scale", Sig(0.0011f, 0.03f, 0.03f)}});
    const Sig rings = {m.node("wave", {{"Vector", Sig(lie, "Vector")}, {"Scale", 1}, {"Distortion", 9}, {"Detail", 2}}, 1), "Fac"};
    const Sig fiber = m.noise(m.stretch(bent, 0.008f, 0.42f, 0.42f), 1, 4, 0.62f), hair = m.noise(m.stretch(bent, 0.03f, 1.9f, 1.9f), 1, 2, 0.6f);
    m.part("Wood color", "Brown where it is sheltered, gray where the weather got it.\nDamp and sun leave broad dark and pale areas.\nDark in the soft rings and between the fibers.");
    const Sig patches = m.noise(m.stretch(bent, 0.0022f, 0.014f, 0.014f), 1, 4, 0.6f);
    const Sig aged = m.ramp(m.math(Add, patches, m.math(Multiply, m.math(Subtract, random, 0.5f), 0.14f)),
                            {{0.32f, 0.12f, 0.066f, 0.036f}, {0.42f, 0.215f, 0.138f, 0.085f}, {0.52f, 0.27f, 0.215f, 0.16f}, {0.66f, 0.33f, 0.3f, 0.26f}});
    const Sig weathered = m.mix(MultiplyColor, 1, aged, m.ramp(m.noise(m.stretch(bent, 0.0035f, 0.011f, 0.011f), 1, 5, 0.62f, 0.8f), {{0.34f, 0.36f, 0.31f, 0.28f}, {0.47f, 0.85f, 0.82f, 0.79f}, {0.56f, 1.05f, 1.05f, 1.05f}, {0.68f, 1.5f, 1.47f, 1.42f}}));
    const Sig ringed = m.mix(MultiplyColor, 0.75f, weathered, m.ramp(rings, {{0.05f, 0.42f, 0.37f, 0.33f}, {0.55f, 1, 1, 1}}));
    const Sig fibered = m.mix(MultiplyColor, 0.9f, ringed, m.ramp(m.math(Add, m.math(Multiply, fiber, 0.65f), m.math(Multiply, hair, 0.35f)), {{0.36f, 0.3f, 0.27f, 0.24f}, {0.5f, 0.88f, 0.87f, 0.85f}, {0.64f, 1.4f, 1.4f, 1.4f}}));
    // The peaks of a noise stretched along the grain are long and pointed at both ends, as splits are. Not the lines where
    // it crosses a value: those close on themselves, and drew hairpins.
    m.part("Splits", "Long pointed tears along the grain, many short checks, and the wood's pores.\nMap Range's From Min: lower for more.");
    const Sig split = m.range(m.noise(m.stretch(bent, 0.0035f, 0.095f, 0.095f), 1, 3, 0.45f), 0.665f, 0.7f);
    const Sig check = m.range(m.noise(m.stretch(bent, 0.011f, 0.36f, 0.36f), 1, 2, 0.5f), 0.66f, 0.73f);
    const Sig pores = m.range(m.noise(m.stretch(bent, 0.05f, 1.3f, 1.3f), 1, 1, 0.5f), 0.62f, 0.72f);
    m.part("Knot faces", "Dark rings round the heart, cracked outward from it, with a darker rim where the grain parts.");
    const Sig inKnot = m.range(Sig(knots, "Knot"), 0, 0.05f);
    const Sig knotRings = m.math(Sine, m.math(Add, m.math(Multiply, Sig(knots, "Knot"), 42), m.math(Multiply, m.noise(board, 0.16f, 2, 0.5f), 6)));
    const Sig knotColor = m.ramp(m.range(knotRings, -1, 1), {{0, 0.06f, 0.031f, 0.018f}, {1, 0.17f, 0.095f, 0.054f}});
    const Sig star = m.math(Absolute, m.math(Subtract, m.noise(Sig(knots, "Direction"), 2.6f, 2, 0.5f), 0.5f));
    const Sig knotCrack = m.math(Multiply, m.range(star, 0.008f, 0.03f, 1, 0), m.range(Sig(knots, "Knot"), 0.06f, 0.3f));
    const Sig heart = m.range(Sig(knots, "Knot"), 0.8f, 0.92f);
    const Sig rimmed = m.mix(MultiplyColor, m.range(Sig(knots, "Near"), 0.55f, 1), fibered, Sig(0.42f, 0.34f, 0.29f));
    const Sig knotted = m.mix(Mix, inKnot, rimmed, knotColor);
    const Sig crack = m.math(Maximum, m.math(Maximum, split, m.math(Multiply, check, 0.8f)), m.math(Maximum, knotCrack, heart));
    m.part("Edges", "Worn pale outside, dirty in corners.");
    const int edge = m.node("edge", {{"Radius", m.sized(7)}});
    const Sig worn = m.math(Multiply, Sig(edge, "Convex"), m.range(fiber, 0.35f, 0.6f, 0.2f, 0.8f));
    const Sig edged = m.mix(Mix, m.math(Multiply, worn, 0.6f), knotted, Sig(0.4f, 0.34f, 0.27f));
    const Sig dirty = m.mix(MultiplyColor, Sig(edge, "Concave"), edged, Sig(0.4f, 0.36f, 0.32f));
    const Sig pored = m.mix(MultiplyColor, m.math(Multiply, pores, 0.75f), dirty, Sig(0.3f, 0.25f, 0.21f));
    const Sig color = m.mix(Mix, crack, pored, Sig(0.012f, 0.009f, 0.007f));
    // Hard rings and fibers proud, splits deep, knots harder than the board so a little proud too.
    m.part("Wood relief", "Hard rings, fibers and knots proud, splits deep.");
    const Sig surface = m.math(Add, m.math(Multiply, rings, 0.45f), m.math(Add, m.math(Multiply, fiber, 1.5f), m.math(Multiply, hair, 0.3f)));
    const Sig withKnots = m.math(Add, surface, m.math(Multiply, inKnot, m.range(knotRings, -1, 1, 0.5f, 0.75f)));
    const Sig relief = m.math(Subtract, withKnots, m.math(Add, m.math(Multiply, crack, 2.2f), m.math(Multiply, pores, 0.35f)));
    return {bent, fiber, inKnot, crack, relief, color, Sig(edge, "Convex")};
}
} // namespace

ShaderGraph shaderRustGraph() {
    Maker m;
    m.start();
    const Rust r = rust(m);
    m.part("Last of the paint", "Flecks of the old paint, left in a few places. The color is theirs.");
    const Sig flecks = m.range(m.math(Add, m.noise(m.at, 0.045f, 7, 0.66f, 0.4f), m.range(m.noise(m.at, 0.004f, 2, 0.5f), 0.5f, 0.62f, -0.16f, 0.02f)), 0.605f, 0.612f);
    const Sig flecked = m.mix(Mix, flecks, r.color, Sig(0.42f, 0.4f, 0.34f));
    m.part("Edges", "Rubbed to fresher, brighter rust outside, dark in inside corners.");
    const int edge = m.node("edge", {{"Radius", m.sized(8)}});
    const Sig rubbed = m.mix(Mix, m.math(Multiply, Sig(edge, "Convex"), m.range(r.relief, 1, 1.4f, 0.05f, 0.6f)), flecked, Sig(0.5f, 0.2f, 0.06f));
    const Sig color = m.mix(MultiplyColor, Sig(edge, "Concave"), rubbed, Sig(0.4f, 0.33f, 0.32f));
    const Dusted d = dust(m, color, Sig(edge, "Concave"));
    m.part("Surface", "Matte all over, rough to the touch.");
    const Sig rough = m.range(r.relief, 0.8f, 1.6f, 0.97f, 0.74f);
    return m.finish(d.color, 0, rough, m.bump(m.math(Add, r.relief, m.math(Multiply, flecks, 0.5f)), 4), 0.35f);
}

ShaderGraph shaderRustLeaksGraph() {
    Maker m;
    m.start();
    const Rust r = rust(m);
    m.part("Where it rusts", "Ragged patches, loose spots, and more readily in corners and on edges.\nPatches' From Min and From Max: lower for more rust.");
    const Sig field = m.noise(m.at, 0.0042f, 5, 0.66f, 0.5f);
    const int edge = m.node("edge", {{"Radius", m.sized(9)}});
    const Sig eaten = m.math(Add, field, m.math(Multiply, m.math(Add, Sig(edge, "Convex"), Sig(edge, "Concave")), 0.08f));
    const Sig patch = m.range(eaten, 0.575f, 0.583f);
    const int dots = m.node("voronoi", {{"Vector", m.at}, {"Scale", 0.02f}});
    const Sig spot = m.range(m.math(Subtract, m.math(Multiply, m.math(Power, Sig(m.node("separatergb", {{"Color", Sig(dots, "Color")}}), "R"), 5), 0.24f),
                                    m.math(Add, Sig(dots, "Distance"), m.math(Multiply, m.math(Subtract, field, 0.5f), 0.4f))), 0, 0.02f);
    const Sig rusted = m.math(Maximum, patch, spot);
    m.part("Leaks", "Water carries the rust down: from the rust itself (Source), and from the edges it drips over.\nLength, Width and Amount shape the runs.");
    const int streaks = m.node("streaks", {{"Length", m.sized(650)}, {"Width", m.sized(34)}, {"Amount", 0.35f}, {"Edge Angle", 235}, {"Leaks", 0}, {"Source", rusted}});
    const Sig halo = m.range(eaten, 0.53f, 0.58f, 0, 0.8f);
    const Sig wet = m.math(Maximum, m.math(Maximum, Sig(streaks, "From Source"), m.math(Multiply, Sig(streaks, "Under Edges"), 0.85f)), m.math(Power, halo, 2));
    m.part("Paint", "The color is the paint's. Old and cloudy, then tinted by the stain: yellow, orange, brown.");
    const Sig paint = {m.node("rgb", {{"Color", Sig(0.46f, 0.51f, 0.5f)}}), "Color"};
    const Sig clouds = m.ramp(m.noise(m.at, 0.012f, 6, 0.65f, 0.5f), {{0.34f, 0.5f, 0.5f, 0.49f}, {0.5f, 0.9f, 0.9f, 0.88f}, {0.68f, 1.12f, 1.12f, 1.1f}});
    const Sig painted = m.mix(MultiplyColor, 1, paint, clouds);
    const Sig tint = m.ramp(wet, {{0, 1, 1, 1}, {0.22f, 1, 0.8f, 0.48f}, {0.5f, 0.95f, 0.43f, 0.1f}, {0.8f, 0.6f, 0.18f, 0.03f}, {1, 0.3f, 0.08f, 0.02f}});
    const Sig stained = m.mix(MultiplyColor, 1, painted, tint);
    m.part("Lifted paint", "The paint's edge curls up round the rust: pale on its lip, the rust in its shade.\nMap Range's From Max: how wide the lip is.");
    const Coat c = coat(m, m.math(Subtract, 1, eaten), 0.425f, 0.012f);
    const Sig lipped = m.mix(MultiplyColor, c.lip, stained, Sig(1.5f, 1.45f, 1.4f));
    m.part("Rust over paint", "The rust where it came through.");
    const Sig color = m.mix(MultiplyColor, m.math(Multiply, c.shade, 0.8f), m.mix(Mix, rusted, lipped, r.color), Sig(0.22f, 0.15f, 0.13f));
    const Dusted d = dust(m, color, Sig(edge, "Concave"));
    m.part("Surface", "Semi-gloss paint, duller where stained, matte rust. The rust sits lower than the paint.");
    const Sig rough = m.mix(Mix, m.math(Maximum, rusted, d.dust), m.range(wet, 0, 0.7f, 0.5f, 0.78f), 0.92f);
    const Sig relief = m.math(Add, m.math(Multiply, r.relief, m.range(rusted, 0, 1, 0.04f, 1)), m.math(Add, m.range(rusted, 0, 1, 1, 0), m.math(Multiply, c.lip, 0.8f)));
    return m.finish(d.color, 0, rough, m.bump(relief, 3.2f));
}

ShaderGraph shaderScratchedMetalGraph() {
    Maker m;
    m.start();
    const Scratched s = scratches(m, 0.9f, 0.5f);
    m.part("Worn edges", "Nicked and rubbed bright where things knock.");
    const int edge = m.node("edge", {{"Radius", m.sized(8)}});
    const Sig nicks = m.range(m.math(Add, m.math(Multiply, Sig(edge, "Convex"), 0.7f), m.noise(m.at, 0.11f, 6, 0.67f)), 0.68f, 0.8f);
    const Sig marks = m.math(Maximum, m.math(Maximum, s.deep, m.math(Multiply, s.fine, 0.85f)), m.math(Multiply, nicks, 0.85f));
    m.part("Steel", "Dull and smudged, brown where it begins to rust, bright where cut or rubbed.");
    const Sig smudge = m.noise(m.at, 0.011f, 6, 0.64f, 0.9f);
    const Sig steel = m.ramp(smudge, {{0.34f, 0.2f, 0.195f, 0.185f}, {0.48f, 0.36f, 0.36f, 0.355f}, {0.68f, 0.54f, 0.54f, 0.54f}});
    const Sig tarnish = m.range(m.math(Add, m.noise(m.at, 0.019f, 7, 0.68f, 0.6f), m.math(Multiply, Sig(edge, "Concave"), 0.2f)), 0.55f, 0.68f, 0, 0.8f);
    const Sig browned = m.mix(Mix, tarnish, steel, Sig(0.135f, 0.06f, 0.026f));
    const Sig bright = m.mix(Mix, marks, browned, Sig(0.66f, 0.65f, 0.63f));
    const Sig color = m.mix(MultiplyColor, Sig(edge, "Concave"), bright, Sig(0.35f, 0.32f, 0.29f));
    const Dusted d = dust(m, color, Sig(edge, "Concave"));
    m.part("Surface", "Metal where clean, not where rusty or dusty. Scratches shine, and cut in.");
    const Sig covered = m.math(Maximum, m.math(Multiply, tarnish, m.range(marks, 0, 1, 1, 0)), d.dust);
    const Sig rough = m.mix(Mix, covered, m.mix(Mix, marks, m.range(smudge, 0.35f, 0.65f, 0.58f, 0.36f), 0.25f), 0.85f);
    const Sig relief = m.math(Subtract, m.math(Multiply, m.noise(m.at, 0.05f, 2, 0.5f), 1.2f), m.math(Add, m.math(Multiply, s.deep, 0.9f), m.math(Add, m.math(Multiply, s.fine, 0.3f), m.math(Multiply, nicks, 0.35f))));
    return m.finish(d.color, m.range(covered, 0, 0.8f, 1, 0), rough, m.bump(relief, 0.9f));
}

ShaderGraph shaderScratchedPaintGraph() {
    Maker m;
    m.start();
    const Scratched s = scratches(m, 0.8f, 0.5f);
    m.part("Where the paint is gone", "Flakes along outside edges (Edge Wear), chips here and there, and the deep scratches.\nPaint gone's From Min and From Max: lower for more wear.");
    const int edge = m.node("edge", {{"Radius", m.sized(14)}});
    const Sig flakes = m.noise(m.at, 0.042f, 5, 0.52f, 0.5f);
    const Sig wear = m.math(Add, m.math(Add, m.math(Multiply, Sig(edge, "Convex"), 0.34f), flakes), m.math(Add, m.range(m.noise(m.at, 0.005f, 3, 0.5f), 0.42f, 0.66f, -0.06f, 0.07f), m.math(Multiply, s.deep, 0.34f)));
    const Sig bare = m.range(wear, 0.63f, 0.635f);
    const Coat c = coat(m, m.math(Subtract, 1, wear), 0.386f, 0.05f);
    const Sig primer = c.off;
    const Sig halo = m.range(wear, 0.54f, 0.63f);
    m.part("Paint", "The color is the paint's. Faded in clouds, whitened by fine scratches, stained brown round each chip,\npale where its edge lifts, then a rim of primer in its shade.");
    const Sig paint = {m.node("rgb", {{"Color", Sig(0.43f, 0.17f, 0.025f)}}), "Color"};
    const Sig faded = m.mix(MultiplyColor, 1, paint, m.ramp(m.noise(m.at, 0.009f, 6, 0.66f, 0.6f), {{0.34f, 0.45f, 0.45f, 0.46f}, {0.5f, 0.88f, 0.88f, 0.88f}, {0.66f, 1.2f, 1.25f, 1.5f}}));
    const Sig hazed = m.mix(Mix, m.math(Multiply, s.fine, 0.8f), faded, Sig(0.62f, 0.5f, 0.34f));
    const Sig stained = m.mix(MultiplyColor, m.math(Multiply, halo, 0.55f), hazed, Sig(0.42f, 0.24f, 0.13f));
    const Sig lipped = m.mix(MultiplyColor, c.lip, stained, Sig(1.8f, 1.85f, 2.1f));
    const Sig primed = m.mix(Mix, primer, lipped, Sig(0.36f, 0.33f, 0.28f));
    m.part("Bare metal", "Old steel, rusting from the middle of each chip, still bright where freshly scratched.");
    const Sig corrode = m.noise(m.at, 0.03f, 7, 0.68f, 0.5f);
    const Sig steel = m.ramp(corrode, {{0.36f, 0.3f, 0.29f, 0.28f}, {0.46f, 0.15f, 0.125f, 0.11f}, {0.52f, 0.11f, 0.042f, 0.018f}, {0.64f, 0.27f, 0.09f, 0.024f}});
    const Sig fresh = m.math(Multiply, s.deep, 0.75f);
    const Sig metal = m.mix(Mix, fresh, steel, Sig(0.55f, 0.54f, 0.52f));
    const Sig color = m.mix(MultiplyColor, m.math(Maximum, Sig(edge, "Concave"), m.math(Multiply, c.shade, 0.75f)), m.mix(Mix, bare, primed, metal), Sig(0.3f, 0.26f, 0.23f));
    const Dusted d = dust(m, color, Sig(edge, "Concave"));
    m.part("Surface", "Worn paint is half dull. Only steel that isn't rusty is metal.\nThe paint lifts at its edge, then steps down to its primer, then to the metal.");
    const Sig clean = m.math(Multiply, bare, m.math(Maximum, m.range(corrode, 0.46f, 0.51f, 1, 0), fresh));
    const Sig rough = m.mix(Mix, d.dust, m.mix(Mix, bare, m.mix(Mix, primer, 0.48f, 0.8f), m.range(clean, 0, 1, 0.9f, 0.4f)), 0.92f);
    const Sig relief = m.math(Subtract, m.math(Add, m.math(Multiply, corrode, m.range(bare, 0, 1, 0.15f, 0.9f)), m.math(Multiply, c.lip, 1.5f)), m.math(Add, m.math(Multiply, primer, 0.5f), m.math(Add, m.math(Multiply, bare, 0.6f), m.math(Multiply, s.fine, 0.2f))));
    return m.finish(d.color, m.math(Multiply, clean, m.range(d.dust, 0, 0.5f, 0.95f, 0)), rough, m.bump(relief, 1.8f));
}

ShaderGraph shaderWeatheredWoodGraph() {
    Maker m;
    m.start();
    const Wood w = wood(m);
    m.part("Surface", "Dry and matte.");
    return m.finish(w.color, 0, m.range(w.fiber, 0.35f, 0.65f, 0.94f, 0.78f), m.bump(w.relief, 2.4f), 0.35f);
}

ShaderGraph shaderPaintedWoodGraph() {
    Maker m;
    m.start();
    const Wood w = wood(m);
    m.part("What paint is left", "Long islands along the grain, gone first from edges, knots and splits.\nThe bare wood shows where the last Subtract here is under 0.5.");
    const Sig islands = m.noise(m.stretch(w.bent, 0.0042f, 0.024f, 0.024f), 1, 5, 0.6f);
    const Sig held = m.math(Add, m.math(Multiply, islands, 0.88f), m.math(Multiply, w.fiber, 0.12f));
    const Sig lost = m.math(Add, m.math(Multiply, w.convex, 0.12f), m.math(Add, m.math(Multiply, w.knot, 0.07f), m.math(Multiply, w.crack, 0.5f)));
    const Sig left = m.math(Subtract, held, lost);
    // Not a Voronoi's borders: their even net showed. Paint splits with the grain, and breaks across it here and there.
    m.part("Paint cracks", "Long ones that follow the grain, and short breaks across it in places.\nWide near bare wood, hair thin inside the paint.");
    const Sig withGrain = m.math(Absolute, m.math(Subtract, m.noise(m.stretch(w.bent, 0.0045f, 0.085f, 0.085f), 1, 3, 0.5f), 0.5f));
    const Sig acrossIt = m.math(Absolute, m.math(Subtract, m.noise(m.stretch(w.bent, 0.05f, 0.022f, 0.022f), 1, 4, 0.6f), 0.5f));
    const Sig somewhere = m.range(m.noise(m.at, 0.018f, 3, 0.6f), 0.46f, 0.58f, 0.05f, 0);
    const Sig crack = m.math(Maximum, m.range(withGrain, 0, 0.028f, 1, 0), m.range(m.math(Add, acrossIt, somewhere), 0, 0.03f, 1, 0));
    const Sig hairline = m.math(Multiply, m.range(crack, 0.7f, 0.92f), m.range(left, 0.52f, 0.66f, 1, 0.25f));
    m.part("Lifted paint", "The paint curls up where it ends and along its cracks: pale on the lip, the wood in its shade.");
    const Coat c = coat(m, m.math(Subtract, left, m.math(Multiply, crack, m.range(left, 0.5f, 0.61f, 0.09f, 0))), 0.495f, 0.034f);
    const Sig lip = m.math(Maximum, c.lip, m.math(Multiply, crack, m.range(left, 0.5f, 0.64f, 0.8f, 0.1f)));
    m.part("Paint", "The color is the paint's: faded, chalky, with dark lines where it cracked.\nIts broken edge shows the pale undercoat and shades the wood beside it.");
    const Sig coat = {m.node("rgb", {{"Color", Sig(0.14f, 0.27f, 0.26f)}}), "Color"};
    const Sig faded = m.mix(MultiplyColor, 1, coat, m.ramp(m.math(Add, m.math(Multiply, w.fiber, 0.5f), m.math(Multiply, m.noise(m.at, 0.02f, 5, 0.65f), 0.5f)), {{0.36f, 0.45f, 0.45f, 0.45f}, {0.5f, 0.95f, 0.95f, 0.95f}, {0.64f, 2.1f, 1.45f, 1.35f}}));
    const Sig lined = m.mix(MultiplyColor, m.math(Multiply, hairline, 0.85f), faded, Sig(0.16f, 0.14f, 0.12f));
    const Sig edged = m.mix(Mix, m.math(Multiply, m.math(Multiply, lip, 0.8f), m.range(hairline, 0, 0.5f, 1, 0)), lined, Sig(0.42f, 0.42f, 0.36f));
    const Sig color = m.mix(Mix, c.on, m.mix(MultiplyColor, m.math(Multiply, c.shade, 0.9f), w.color, Sig(0.22f, 0.18f, 0.15f)), edged);
    m.part("Surface", "The paint fills the wood's relief and stands over it, its cracks cut into it, its edges curled up.");
    const Sig over = m.math(Subtract, m.math(Add, m.math(Multiply, w.relief, 0.35f), m.math(Add, 1.2f, m.math(Multiply, lip, 1.8f))), m.math(Multiply, hairline, 1.5f));
    const Sig relief = m.math(Add, w.relief, m.math(Multiply, c.on, m.math(Subtract, over, w.relief)));
    return m.finish(color, 0, m.mix(Mix, c.on, m.range(w.fiber, 0.35f, 0.65f, 0.94f, 0.78f), 0.62f), m.bump(relief, 2.2f), 0.4f);
}
} // namespace anvil
