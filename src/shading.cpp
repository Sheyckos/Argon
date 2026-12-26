#include "shading.h"
#include "mesher.h"
#include <algorithm>
#include <charconv>
#include <cmath>
#include <cstdio>
#include <functional>
#include <map>
#include <set>
#include <sstream>

namespace anvil {

namespace {
const float kBig = 1e9f;
SocketDef F(const char* n, float v, float lo = -kBig, float hi = kBig) { return {n, SocketKind::Float, {v, v, v}, true, lo, hi}; }
SocketDef C(const char* n, float r, float g, float b) { return {n, SocketKind::Color, {r, g, b}, true, 0, 1}; }
SocketDef V(const char* n, float x = 0, float y = 0, float z = 0) { return {n, SocketKind::Vector, {x, y, z}, true, -kBig, kBig}; }
SocketDef S(const char* n) { return {n, SocketKind::Shader, {0, 0, 0}, false, 0, 0}; }
SocketDef Pos() { return {"Vector", SocketKind::Vector, {0, 0, 0}, false, 0, 0}; }    // the surface's position, unless linked
SocketDef Nrm() { return {"Normal", SocketKind::Vector, {0, 0, 1}, false, 0, 0}; }    // the surface's normal, unless linked
SocketDef OutF(const char* n) { return {n, SocketKind::Float, {0, 0, 0}, false, 0, 0}; }
SocketDef OutC(const char* n) { return {n, SocketKind::Color, {0, 0, 0}, false, 0, 0}; }
SocketDef OutV(const char* n) { return {n, SocketKind::Vector, {0, 0, 0}, false, 0, 0}; }

const char* const kCategories[] = {"Input", "Shader", "Texture", "Color", "Vector", "Converter", "Output"};
} // namespace

const char* const* shaderCategories(int& count) { count = int(sizeof kCategories / sizeof kCategories[0]); return kCategories; }

const std::vector<NodeDef>& shaderNodeDefs() {
    static const std::vector<NodeDef> defs = {
        {"output", "Material Output", "Output", {S("Surface")}, {}, {}, "Where the material ends: the shader linked here is the surface's."},
        {"principled", "Principled BSDF", "Shader",
         {C("Base Color", 0.8f, 0.8f, 0.8f), F("Metallic", 0, 0, 1), F("Roughness", 0.5f, 0, 1), F("Specular", 1, 0, 2), F("IOR", 1.45f, 1, 4),
          F("Transmission", 0, 0, 1), C("Emission", 0, 0, 0), F("Emission Strength", 1, 0, 1e5f), Nrm()},
         {S("BSDF")}, {}, "Every usual surface in one: paint, plastic, metal, glass, and light."},
        {"glass", "Glass BSDF", "Shader", {C("Color", 1, 1, 1), F("Roughness", 0, 0, 1), F("IOR", 1.5f, 1, 4), Nrm()}, {S("BSDF")}, {},
         "Clear glass and nothing else, as Blender's: it reflects and bends light, the more slanted the more it reflects.\nIts color tints the light going in, and again coming out."},
        {"emission", "Emission", "Shader", {C("Color", 1, 1, 1), F("Strength", 1, 0, 1e5f)}, {S("Emission")}, {}, "A surface that gives light and reflects none."},
        {"mixshader", "Mix Shader", "Shader", {F("Fac", 0.5f, 0, 1), S("Shader A"), S("Shader B")}, {S("Shader")}, {},
         "One shader or the other, B as often as Fac says: 0 all A, 1 all B."},
        {"value", "Value", "Input", {F("Value", 0.5f)}, {OutF("Value")}, {}, "A number, to feed several inputs at once."},
        {"rgb", "RGB", "Input", {C("Color", 0.8f, 0.8f, 0.8f)}, {OutC("Color")}, {}, "A color."},
        {"texcoord", "Texture Coordinate", "Input", {}, {OutV("Object"), OutV("UV"), OutV("Normal")}, {},
         "Where on the part: Object is the part's own coordinates (in its units, so textures keep their size on any face), UV the game mesh's UVs (in the mesh displays), Normal the surface's direction."},
        {"edge", "Edge Wear", "Input", {F("Radius", 2, 0, 1e4f), Nrm()}, {OutF("Convex"), OutF("Concave")}, {},
         "How near an edge, from the part's real shape: Convex on outside edges, where paint chips and metal shines; Concave in inside corners, where dirt and rust gather. 1 at the edge, fading to 0 at Radius (the part's units)."},
        {"streaks", "Water Streaks", "Input",
         {F("Length", 600, 0, 1e6f), F("Width", 40, 1e-3f, 1e5f), F("Amount", 0.6f, 0, 1), F("Edge Angle", 225, 180, 360), F("Leaks", 0.25f, 0, 1),
          {"Source", SocketKind::Float, {0, 0, 0}, false, 0, 1}, Nrm()},
         {OutF("Streaks"), OutF("Under Edges"), OutF("Leaks"), OutF("From Source")}, {"Z up", "Y up", "X up"},
         "Stains left by running water, from the part's real shape: they start under an edge water spills over and run down, fading out within Length. "
         "Edge Angle is the open angle around an edge from which it drips: 180 is flat, 270 a square edge. Amount is how much of the edges drip, Leaks how many streaks start "
         "anywhere else on steep faces. Source: link a mask (rust patches) and it leaks, streaks running down from wherever it is high. Width and Length in the part's units."},
        {"objectinfo", "Object Info", "Input", {}, {OutF("Random")}, {},
         "Random: a number from 0 to 1 of each piece's own (a feature's body, or one copy of a pattern or mirror), so planks in a row don't all look cut from one board."},
        {"knots", "Wood Knots", "Texture", {Pos(), F("Spacing", 120, 1e-3f, 1e6f), F("Size", 20, 0, 1e5f), F("Amount", 0.5f, 0, 1), Nrm()},
         {OutV("Vector"), OutF("Knot"), OutF("Near"), OutV("Direction")}, {"Longest side", "Along X", "Along Y", "Along Z"},
         "Coordinates for wood, bent round knots: give Vector to textures stretched along their X, and their lines wrap each knot's outline. Its X runs along the grain "
         "(Longest side: of each piece). Knot: 0 at the outline to 1 at its heart; Near: 1 at the outline, fading away from it; Direction: the way from the heart, for a knot's own cracks. "
         "Size is the largest radius, Spacing the distance across the grain, three times that along it, in the part's units."},
        {"scratches", "Scratches", "Texture", {Pos(), F("Length", 60, 1e-3f, 1e6f), F("Width", 0.3f, 0, 1e5f), F("Amount", 0.5f, 0, 1), Nrm()},
         {OutF("Fac"), OutF("Random")}, {},
         "Thin random scratches, every way, the same on any shape: 1 in a scratch's middle, 0 outside. Random: each scratch's own number. Length and Width in the part's units."},
        {"fresnel", "Fresnel", "Input", {F("IOR", 1.45f, 1, 4), Nrm()}, {OutF("Fac")}, {}, "How much a glossy surface reflects at this angle: little head-on, all at grazing angles."},
        {"layerweight", "Layer Weight", "Input", {F("Blend", 0.5f, 0, 1), Nrm()}, {OutF("Fresnel"), OutF("Facing")}, {}, "Fresnel and how much the surface turns away, to mix layers by angle."},
        {"noise", "Noise Texture", "Texture", {Pos(), F("Scale", 5, -1e5f, 1e5f), F("Detail", 2, 0, 15), F("Roughness", 0.5f, 0, 1), F("Distortion", 0, 0, 1e3f)},
         {OutF("Fac"), OutC("Color")}, {}, "Smooth random clouds, in layers of finer detail."},
        {"voronoi", "Voronoi Texture", "Texture", {Pos(), F("Scale", 5, -1e5f, 1e5f), F("Randomness", 1, 0, 1)}, {OutF("Distance"), OutC("Color"), OutV("Position")},
         {"F1", "Distance to Edge"}, "Cells: the distance to the nearest random point (or, Distance to Edge, to the cell's border), and a random color per cell."},
        {"checker", "Checker Texture", "Texture", {Pos(), C("Color1", 0.8f, 0.8f, 0.8f), C("Color2", 0.2f, 0.2f, 0.2f), F("Scale", 5, -1e5f, 1e5f)},
         {OutC("Color"), OutF("Fac")}, {}, "A 3D checkerboard."},
        {"wave", "Wave Texture", "Texture", {Pos(), F("Scale", 5, -1e5f, 1e5f), F("Distortion", 0, 0, 1e3f), F("Detail", 2, 0, 15)}, {OutC("Color"), OutF("Fac")},
         {"Bands", "Rings"}, "Stripes or rings, waved by noise."},
        {"image", "Image Texture", "Texture", {{"Vector", SocketKind::Vector, {0, 0, 0}, false, 0, 0}}, {OutC("Color"), OutF("Alpha")}, {"sRGB", "Non-Color"},
         "An image file (PNG, JPG, TIFF, BMP), read at the game mesh's UVs unless linked, repeating. Non-Color for data such as roughness."},
        {"gradient", "Gradient Texture", "Texture", {Pos()}, {OutC("Color"), OutF("Fac")}, {"Linear", "Quadratic", "Spherical", "Radial"},
         "A ramp along x, out from the center, or around z."},
        {"mixcolor", "Mix Color", "Color", {F("Fac", 0.5f, 0, 1), C("A", 0.5f, 0.5f, 0.5f), C("B", 0.5f, 0.5f, 0.5f)}, {OutC("Color")},
         {"Mix", "Multiply", "Add", "Subtract", "Screen", "Darken", "Lighten", "Difference", "Overlay"}, "B blended over A, as much as Fac."},
        {"ramp", "Color Ramp", "Color", {F("Fac", 0.5f, 0, 1)}, {OutC("Color")}, {}, "A number into a color, through the stops of a gradient."},
        {"invert", "Invert", "Color", {F("Fac", 1, 0, 1), C("Color", 0, 0, 0)}, {OutC("Color")}, {}, "The color's opposite."},
        {"brightcontrast", "Bright/Contrast", "Color", {C("Color", 1, 1, 1), F("Bright", 0, -100, 100), F("Contrast", 0, -100, 100)}, {OutC("Color")}, {},
         "Brighter or darker, more or less contrast."},
        {"mapping", "Mapping", "Vector", {Pos(), V("Location"), V("Rotation"), V("Scale", 1, 1, 1)}, {OutV("Vector")}, {},
         "Moves, turns (degrees) and scales the coordinates a texture reads."},
        {"bump", "Bump", "Vector", {F("Strength", 1, 0, 1), F("Distance", 1, 0, 1e3f), F("Height", 1), Nrm()}, {OutV("Normal")}, {},
         "Dents from a height: link a texture to Height, and the result to a shader's Normal."},
        {"vectormath", "Vector Math", "Vector", {V("A"), V("B"), F("Scale", 1)}, {OutV("Vector"), OutF("Value")},
         {"Add", "Subtract", "Multiply", "Divide", "Scale", "Cross Product", "Normalize", "Length", "Dot Product", "Distance"}, "Math on vectors."},
        {"math", "Math", "Converter", {F("A", 0.5f), F("B", 0.5f)}, {OutF("Value")},
         {"Add", "Subtract", "Multiply", "Divide", "Power", "Minimum", "Maximum", "Less Than", "Greater Than", "Modulo", "Absolute", "Floor", "Fraction", "Sine",
          "Cosine", "Square Root"},
         "Math on numbers. One-number operations read A only."},
        {"maprange", "Map Range", "Converter", {F("Value", 1), F("From Min", 0), F("From Max", 1), F("To Min", 0), F("To Max", 1)}, {OutF("Result")},
         {"Clamped", "Not clamped"}, "A number from one range into another."},
        {"separatexyz", "Separate XYZ", "Converter", {V("Vector")}, {OutF("X"), OutF("Y"), OutF("Z")}, {}, "A vector's parts."},
        {"combinexyz", "Combine XYZ", "Converter", {F("X", 0), F("Y", 0), F("Z", 0)}, {OutV("Vector")}, {}, "A vector from its parts."},
        {"separatergb", "Separate RGB", "Converter", {C("Color", 0.8f, 0.8f, 0.8f)}, {OutF("R"), OutF("G"), OutF("B")}, {}, "A color's red, green and blue."},
        {"combinergb", "Combine RGB", "Converter", {F("R", 0, 0, 1), F("G", 0, 0, 1), F("B", 0, 0, 1)}, {OutC("Color")}, {}, "A color from red, green and blue."},
    };
    return defs;
}

const std::vector<NodeDef>& rerouteDefs() { // in SocketKind's order
    static const char* const tip = "A corner or a fork for a wire. It changes nothing.";
    static const std::vector<NodeDef> defs = {
        {"reroutefloat", "Reroute", "Output", {F("Input", 0)}, {OutF("Output")}, {}, tip},
        {"reroutecolor", "Reroute", "Output", {C("Input", 0, 0, 0)}, {OutC("Output")}, {}, tip},
        {"reroutevector", "Reroute", "Output", {V("Input")}, {OutV("Output")}, {}, tip},
        {"rerouteshader", "Reroute", "Output", {S("Input")}, {S("Output")}, {}, tip},
    };
    return defs;
}
bool isReroute(const std::string& type) { return type.starts_with("reroute"); }
const char* rerouteType(SocketKind kind) { return rerouteDefs()[(size_t)kind].type; }
const NodeDef* shaderNodeDef(const std::string& type) {
    for (const NodeDef& d : isReroute(type) ? rerouteDefs() : shaderNodeDefs()) if (type == d.type) return &d;
    return nullptr;
}
const SocketDef* shaderMainInput(const NodeDef& def) {
    if (def.inputs.empty()) return nullptr;
    const std::string t = def.type;
    const char* named = t == "mixcolor" ? "A" : t == "mixshader" ? "Shader A" : t == "invert" ? "Color" : t == "bump" ? "Height" : t == "streaks" ? "Source" : nullptr;
    return named ? shaderSocket(def, named, false) : &def.inputs[0];
}
const SocketDef* shaderFittingSocket(const NodeDef& def, SocketKind kind, bool output) {
    const bool shader = kind == SocketKind::Shader;
    const SocketDef* any = nullptr;
    for (const SocketDef& s : output ? def.outputs : def.inputs) {
        if ((s.kind == SocketKind::Shader) != shader) continue;
        if (s.kind == kind && (output || kind == SocketKind::Vector || shader)) return &s;
        if (!any) any = &s;
    }
    const SocketDef* main = output ? nullptr : shaderMainInput(def);
    return main && (main->kind == SocketKind::Shader) == shader ? main : any;
}
const SocketDef* shaderSocket(const NodeDef& def, const std::string& name, bool output) {
    for (const SocketDef& s : output ? def.outputs : def.inputs) if (name == s.name) return &s;
    return nullptr;
}
ShaderNode* findShaderNode(ShaderGraph& g, int id) { for (ShaderNode& n : g.nodes) if (n.id == id) return &n; return nullptr; }
const ShaderNode* findShaderNode(const ShaderGraph& g, int id) { for (const ShaderNode& n : g.nodes) if (n.id == id) return &n; return nullptr; }

int addShaderNode(ShaderGraph& g, const std::string& type, float x, float y) {
    if (!shaderNodeDef(type)) return 0;
    ShaderNode n;
    n.id = g.nextId++;
    n.type = type;
    n.x = x; n.y = y;
    if (type == "ramp") n.stops = {{0, 0, 0, 0}, {1, 1, 1, 1}};
    g.nodes.push_back(n);
    return n.id;
}
void removeShaderNode(ShaderGraph& g, int id) {
    // A reroute point's wires join again, straight from what fed it.
    if (const ShaderNode* n = findShaderNode(g, id); n && isReroute(n->type))
        if (const ShaderLink* into = shaderLinkInto(g, id, "Input")) {
            const ShaderLink source = *into;
            for (ShaderLink& l : g.links) if (l.from == id) { l.from = source.from; l.fromSocket = source.fromSocket; l.place = 0; }
        }
    g.nodes.erase(std::remove_if(g.nodes.begin(), g.nodes.end(), [&](const ShaderNode& n) { return n.id == id; }), g.nodes.end());
    g.links.erase(std::remove_if(g.links.begin(), g.links.end(), [&](const ShaderLink& l) { return l.from == id || l.to == id; }), g.links.end());
    std::erase_if(g.pins, [&](const ShaderPin& p) { return p.node == id; });
}
std::string shaderNodeName(const ShaderNode& n) {
    if (!n.name.empty()) return n.name;
    const NodeDef* d = shaderNodeDef(n.type);
    return d ? d->label : "Unknown: " + n.type;
}
bool shaderPinned(const ShaderGraph& g, int node, const std::string& input) {
    return std::any_of(g.pins.begin(), g.pins.end(), [&](const ShaderPin& p) { return p.node == node && p.input == input; });
}
void pinShader(ShaderGraph& g, int node, const std::string& input, bool on) {
    std::erase_if(g.pins, [&](const ShaderPin& p) { return p.node == node && p.input == input; });
    if (on) g.pins.push_back({node, input});
}
const ShaderLink* shaderLinkInto(const ShaderGraph& g, int to, const std::string& toSocket) {
    for (const ShaderLink& l : g.links) if (l.to == to && l.toSocket == toSocket) return &l;
    return nullptr;
}
std::set<int> shaderUpstream(const ShaderGraph& g, std::set<int> nodes) {
    std::vector<int> todo(nodes.begin(), nodes.end());
    while (!todo.empty()) {
        const int id = todo.back();
        todo.pop_back();
        for (const ShaderLink& l : g.links) if (l.to == id && nodes.insert(l.from).second) todo.push_back(l.from);
    }
    return nodes;
}
std::set<int> shaderDownstream(const ShaderGraph& g, std::set<int> nodes) {
    std::vector<int> todo(nodes.begin(), nodes.end());
    while (!todo.empty()) {
        const int id = todo.back();
        todo.pop_back();
        for (const ShaderLink& l : g.links) if (l.from == id && nodes.insert(l.to).second) todo.push_back(l.to);
    }
    return nodes;
}
std::vector<const ShaderLink*> shaderLinksFrom(const ShaderGraph& g, int node, const std::string& socket) {
    struct End { int place; float y, x; const ShaderLink* link; };
    std::vector<End> ends;
    for (const ShaderLink& l : g.links) {
        const ShaderNode* n = l.from == node && l.fromSocket == socket ? findShaderNode(g, l.to) : nullptr;
        if (n) ends.push_back({l.place > 0 ? l.place : 1 << 30, shaderSocketY(*n, l.toSocket, false), n->x, &l});
    }
    std::stable_sort(ends.begin(), ends.end(), [](const End& a, const End& b) { return a.place != b.place ? a.place < b.place : a.y != b.y ? a.y < b.y : a.x < b.x; });
    std::vector<const ShaderLink*> out;
    for (const End& e : ends) out.push_back(e.link);
    return out;
}
const ShaderLink* shaderSourceInto(const ShaderGraph& g, int to, const std::string& toSocket) {
    const ShaderLink* l = shaderLinkInto(g, to, toSocket);
    while (l) { // links make no loop, so this ends
        const ShaderNode* n = findShaderNode(g, l->from);
        const ShaderLink* before = n && isReroute(n->type) ? shaderLinkInto(g, n->id, "Input") : nullptr;
        if (!before) break;
        l = before;
    }
    return l;
}
int shaderLinkEnd(const ShaderGraph& g, const ShaderLink& link, int dir) {
    const ShaderLink* l = &link;
    for (;;) {
        const int id = dir > 0 ? l->to : l->from;
        const ShaderNode* n = findShaderNode(g, id);
        if (!n || !isReroute(n->type)) return id;
        const ShaderLink* next = nullptr;
        if (dir < 0) next = shaderLinkInto(g, id, "Input");
        else if (const auto after = shaderLinksFrom(g, id, "Output"); after.size() == 1) next = after[0];
        if (!next) return id;
        l = next;
    }
}
int shaderWalk(const ShaderGraph& g, ShaderWalk& walk, int at, int dx, int dy) {
    using Stop = ShaderWalk::Stop;
    if (walk.node != at) { walk.node = at; walk.stop = Stop::OnNode; walk.dir = 0; walk.back.clear(); } // another node was picked: a new path
    const ShaderNode* n = findShaderNode(g, at);
    const NodeDef* d = n ? shaderNodeDef(n->type) : nullptr;
    if (!d) return at;
    // The points with a link, on one side.
    auto points = [&](int side) {
        std::vector<std::string> names;
        for (const SocketDef& s : side > 0 ? d->outputs : d->inputs) if (side > 0 ? !shaderLinksFrom(g, at, s.name).empty() : shaderLinkInto(g, at, s.name) != nullptr) names.push_back(s.name);
        return names;
    };
    auto indexOf = [](const std::vector<std::string>& names, const std::string& name) { return int(std::find(names.begin(), names.end(), name) - names.begin()); };
    auto chosen = [&](const std::vector<const ShaderLink*>& links, int to, const std::string& toSocket) {
        for (size_t k = 0; k < links.size(); ++k) if (links[k]->to == to && links[k]->toSocket == toSocket) return (int)k;
        return -1;
    };
    // What it stands on may have been unlinked meanwhile.
    if (walk.stop != Stop::OnNode) {
        const auto names = points(walk.side);
        if (indexOf(names, walk.socket) == (int)names.size()) walk.stop = Stop::OnNode;
        else if (walk.stop == Stop::OnHub && chosen(shaderLinksFrom(g, at, walk.socket), walk.to, walk.toSocket) < 0) walk.stop = names.size() > 1 ? Stop::OnPoint : Stop::OnNode;
    }
    auto land = [&](const ShaderLink& l, int dir) {
        const int end = shaderLinkEnd(g, l, dir);
        if (walk.dir != dir) walk.back.clear();
        walk.dir = dir;
        walk.back.push_back(at);
        walk.stop = Stop::OnNode;
        return walk.node = end;
    };
    auto pickHub = [&](const ShaderLink& l) {
        walk.stop = Stop::OnHub;
        walk.to = l.to; walk.toSocket = l.toSocket;
        walk.hubs[{at, walk.socket}] = {l.to, l.toSocket};
    };
    auto pickPoint = [&](int side, const std::string& name) {
        walk.stop = Stop::OnPoint;
        walk.side = side; walk.socket = name;
        walk.points[{at, side}] = name;
    };
    // On from the point it stands on: to its hub when there's a choice, else to the node at the other end.
    auto onward = [&]() {
        if (walk.side < 0) return land(*shaderLinkInto(g, at, walk.socket), -1);
        const auto links = shaderLinksFrom(g, at, walk.socket);
        if (links.size() == 1) return land(*links[0], 1);
        const auto last = walk.hubs.find({at, walk.socket});
        const int k = last != walk.hubs.end() ? chosen(links, last->second.first, last->second.second) : 0;
        pickHub(*links[(size_t)std::max(0, k)]);
        return at;
    };
    if (dx) {
        if (walk.stop == Stop::OnNode) {
            if (dx == -walk.dir) { // back along the path
                while (!walk.back.empty()) {
                    const int to = walk.back.back();
                    walk.back.pop_back();
                    if (walk.back.empty()) walk.dir = 0;
                    if (findShaderNode(g, to)) return walk.node = to;
                }
                walk.dir = 0;
            }
            const auto names = points(dx);
            if (names.empty()) return at;
            const auto last = walk.points.find({at, dx});
            const int k = last != walk.points.end() ? indexOf(names, last->second) : 0;
            const std::string& name = names[k < (int)names.size() ? (size_t)k : 0];
            if (names.size() > 1) { pickPoint(dx, name); return at; }
            walk.side = dx; walk.socket = name;
            return onward();
        }
        if (dx == walk.side) {
            if (walk.stop == Stop::OnPoint) return onward();
            const auto links = shaderLinksFrom(g, at, walk.socket);
            return land(*links[(size_t)chosen(links, walk.to, walk.toSocket)], 1);
        }
        walk.stop = walk.stop == Stop::OnHub && points(walk.side).size() > 1 ? Stop::OnPoint : Stop::OnNode;
        return at;
    }
    if (dy && walk.stop == Stop::OnPoint) {
        const auto names = points(walk.side);
        pickPoint(walk.side, names[(size_t)std::clamp(indexOf(names, walk.socket) + dy, 0, (int)names.size() - 1)]);
    } else if (dy && walk.stop == Stop::OnHub) {
        const auto links = shaderLinksFrom(g, at, walk.socket);
        pickHub(*links[(size_t)std::clamp(chosen(links, walk.to, walk.toSocket) + dy, 0, (int)links.size() - 1)]);
    }
    return at;
}
int rerouteShaderLink(ShaderGraph& g, size_t link, float x, float y) {
    if (link >= g.links.size()) return 0;
    const ShaderLink l = g.links[link];
    const ShaderNode* from = findShaderNode(g, l.from);
    const NodeDef* d = from ? shaderNodeDef(from->type) : nullptr;
    const SocketDef* s = d ? shaderSocket(*d, l.fromSocket, true) : nullptr;
    if (!s) return 0;
    const int id = addShaderNode(g, rerouteType(s->kind), x - kRerouteSize / 2, y - kRerouteSize / 2);
    g.links.erase(g.links.begin() + (std::ptrdiff_t)link);
    g.links.push_back({l.from, id, l.fromSocket, "Input", l.place}); // its point stays where it was on the hub
    g.links.push_back({id, l.to, "Output", l.toSocket});
    return id;
}
void unlinkShaderInput(ShaderGraph& g, int to, const std::string& toSocket) {
    g.links.erase(std::remove_if(g.links.begin(), g.links.end(), [&](const ShaderLink& l) { return l.to == to && l.toSocket == toSocket; }), g.links.end());
}
bool linkShaderNodes(ShaderGraph& g, int from, const std::string& fromSocket, int to, const std::string& toSocket, std::string* why) {
    auto fail = [&](const char* text) { if (why) *why = text; return false; };
    const ShaderNode* a = findShaderNode(g, from);
    const ShaderNode* b = findShaderNode(g, to);
    const NodeDef* da = a ? shaderNodeDef(a->type) : nullptr;
    const NodeDef* db = b ? shaderNodeDef(b->type) : nullptr;
    const SocketDef* out = da ? shaderSocket(*da, fromSocket, true) : nullptr;
    const SocketDef* in = db ? shaderSocket(*db, toSocket, false) : nullptr;
    if (!out || !in) return fail("That socket doesn't exist.");
    if (from == to) return fail("A node can't feed itself.");
    // Reroute points take the kind of what is linked into them, on through those after them; one that nothing feeds takes
    // the kind of the input it is linked to.
    std::vector<int> turned; // the points that change
    SocketKind kind = out->kind;
    auto turn = [&](int start) {
        const bool shader = kind == SocketKind::Shader;
        turned = {start};
        for (size_t k = 0; k < turned.size(); ++k)
            for (const ShaderLink& l : g.links) {
                if (l.from != turned[k]) continue;
                const ShaderNode* n = findShaderNode(g, l.to);
                const NodeDef* nd = n ? shaderNodeDef(n->type) : nullptr;
                const SocketDef* s = nd ? shaderSocket(*nd, l.toSocket, false) : nullptr;
                if (s && isReroute(n->type)) { if (std::find(turned.begin(), turned.end(), l.to) == turned.end()) turned.push_back(l.to); }
                else if (s && (s->kind == SocketKind::Shader) != shader) return false;
            }
        return true;
    };
    const bool differ = (out->kind == SocketKind::Shader) != (in->kind == SocketKind::Shader);
    bool fits = !differ;
    if (isReroute(b->type)) fits = turn(to);
    else if (differ && isReroute(a->type) && !shaderLinkInto(g, from, "Input")) { kind = in->kind; fits = turn(from); }
    if (!fits) return fail("Shaders link only into shader inputs, and values only into values.");
    // A loop: the input's node already feeds the output's node.
    std::set<int> seen;
    std::function<bool(int)> reaches = [&](int at) {
        if (at == from) return true;
        if (!seen.insert(at).second) return false;
        for (const ShaderLink& l : g.links) if (l.from == at && reaches(l.to)) return true;
        return false;
    };
    if (reaches(to)) return fail("That would make a loop.");
    unlinkShaderInput(g, to, toSocket);
    g.links.push_back({from, to, fromSocket, toSocket});
    for (int id : turned) findShaderNode(g, id)->type = rerouteType(kind);
    if (why) why->clear();
    return true;
}

std::array<float, 3> shaderInputValue(const ShaderNode& n, const SocketDef& s) {
    auto it = n.values.find(s.name);
    if (it != n.values.end()) return it->second;
    return {s.def[0], s.def[1], s.def[2]};
}

ShaderGraph defaultShaderGraph(const Material& m) {
    ShaderGraph g;
    const int bsdf = addShaderNode(g, "principled", 0, 0);
    const int out = addShaderNode(g, "output", 320, 0);
    ShaderNode& p = *findShaderNode(g, bsdf);
    // Node colors are linear, as Blender's; the material's plain color is sRGB.
    p.values["Base Color"] = {(float)std::pow(std::clamp(m.color[0], 0.0, 1.0), 2.2), (float)std::pow(std::clamp(m.color[1], 0.0, 1.0), 2.2),
                              (float)std::pow(std::clamp(m.color[2], 0.0, 1.0), 2.2)};
    auto one = [&](const char* name, double v) { p.values[name] = {(float)v, (float)v, (float)v}; };
    one("Metallic", m.metallic);
    one("Roughness", m.roughness);
    one("Specular", m.specular);
    one("IOR", std::max(1.0, m.transparency > 0 && m.ior <= 1.0001 ? 1.45 : m.ior));
    one("Transmission", m.transparency);
    linkShaderNodes(g, bsdf, "BSDF", out, "Surface", nullptr);
    return g;
}

const ShaderNode* outputPrincipled(const ShaderGraph& g) {
    for (const ShaderNode& n : g.nodes) {
        if (n.type != "output") continue;
        const ShaderLink* l = shaderSourceInto(g, n.id, "Surface");
        const ShaderNode* p = l ? findShaderNode(g, l->from) : nullptr;
        return p && p->type == "principled" ? p : nullptr;
    }
    return nullptr;
}

// The Glass BSDF on the graph's output, or null.
static const ShaderNode* outputGlass(const ShaderGraph& g) {
    for (const ShaderNode& n : g.nodes) {
        if (n.type != "output") continue;
        const ShaderLink* l = shaderSourceInto(g, n.id, "Surface");
        const ShaderNode* p = l ? findShaderNode(g, l->from) : nullptr;
        return p && p->type == "glass" ? p : nullptr;
    }
    return nullptr;
}

void syncPlainFromGraph(Material& m) {
    if (const ShaderNode* p = outputGlass(m.graph)) {
        const NodeDef* d = shaderNodeDef("glass");
        auto at = [&](const char* name) { return shaderInputValue(*p, *shaderSocket(*d, name, false)); };
        if (!shaderLinkInto(m.graph, p->id, "Color")) for (int k = 0; k < 3; ++k) m.color[k] = std::pow(std::clamp((double)at("Color")[k], 0.0, 1.0), 2 / 2.2);
        if (!shaderLinkInto(m.graph, p->id, "Roughness")) m.roughness = at("Roughness")[0];
        if (!shaderLinkInto(m.graph, p->id, "IOR")) m.ior = at("IOR")[0];
        m.metallic = 0; m.specular = 0.5; m.transparency = 1;
        return;
    }
    const ShaderNode* p = outputPrincipled(m.graph);
    if (!p) return;
    const NodeDef* d = shaderNodeDef("principled");
    auto value = [&](const char* name, double& out) {
        if (shaderLinkInto(m.graph, p->id, name)) return;
        out = shaderInputValue(*p, *shaderSocket(*d, name, false))[0];
    };
    if (!shaderLinkInto(m.graph, p->id, "Base Color")) {
        const std::array<float, 3> c = shaderInputValue(*p, *shaderSocket(*d, "Base Color", false));
        for (int k = 0; k < 3; ++k) m.color[k] = std::pow(std::clamp((double)c[k], 0.0, 1.0), 1 / 2.2);
    }
    value("Metallic", m.metallic);
    value("Roughness", m.roughness);
    value("Specular", m.specular);
    value("IOR", m.ior);
    value("Transmission", m.transparency);
}

// --- GLSL ---
namespace {
// Helpers every graph may call. PI, basis(), fresnelDielectric() and bumpEps come from the tracer.
const char* const kNodePrelude = R"(
uvec3 pcg3d(uvec3 v) {
    v = v * 1664525u + 1013904223u;
    v.x += v.y * v.z; v.y += v.z * v.x; v.z += v.x * v.y;
    v ^= v >> 16u;
    v.x += v.y * v.z; v.y += v.z * v.x; v.z += v.x * v.y;
    return v;
}
vec3 hash33(vec3 p) { return vec3(pcg3d(uvec3(ivec3(floor(p))))) * (1.0 / 4294967295.0); }
// Edge Wear: probes around P (meters) out to r on the surface's plane, golden-angle spiral, nearer probes first. A
// probe is concave when a ray along the plane toward it meets the part (a wall rising), convex when the surface
// under it has fallen away by more than a third of its distance (a ray down from above finds nothing, or finds it
// lower). A point on a straight edge has half its probes past it, hence the factor 2; each fades out with distance as
// fewer probes reach past. Uses the tracer's scene (trace(), basis()), the same in every view and the bake.
vec2 edgeWear(vec3 P, vec3 N, float r) {
    if (nodeCount == 0 || !(r > 0.0)) return vec2(0.0);
    vec3 T, B;
    basis(N, T, B);
    float convex = 0.0, concave = 0.0;
    const int K = 12;
    for (int i = 0; i < K; ++i) {
        float d = r * (float(i) + 0.5) / float(K), a = float(i) * 2.39996323;
        vec3 dir = T * cos(a) + B * sin(a);
        float t; int tri; vec2 bc;
        if (trace(P + N * (0.05 * r), dir, d, true, t, tri, bc)) { concave += 1.0; continue; }
        float up = 0.5 * r, slack = 0.35 * d + 1e-3 * r;
        if (!trace(P + dir * d + N * up, -N, up + slack, true, t, tri, bc)) convex += 1.0; // any hit in range: still there
    }
    return clamp(vec2(convex, concave) * (2.0 / float(K)), 0.0, 1.0);
}
// An Edge Wear node's value: slot is its number in its graph. The normal view defines its own, which keeps the
// first two per pixel while the view holds still (EDGE_CACHE); everywhere else it is traced each time.
#ifndef EDGE_CACHE
vec2 edgeWearAt(int slot, vec3 P, vec3 N, float r) { return edgeWear(P, N, r); }
#endif
float gdot(vec3 i, vec3 f, vec3 o) { return dot(hash33(i + o) * 2.0 - 1.0, f - o); }
float gnoise(vec3 p) {
    vec3 i = floor(p), f = fract(p);
    vec3 u = f * f * f * (f * (f * 6.0 - 15.0) + 10.0);
    return mix(mix(mix(gdot(i, f, vec3(0, 0, 0)), gdot(i, f, vec3(1, 0, 0)), u.x), mix(gdot(i, f, vec3(0, 1, 0)), gdot(i, f, vec3(1, 1, 0)), u.x), u.y),
               mix(mix(gdot(i, f, vec3(0, 0, 1)), gdot(i, f, vec3(1, 0, 1)), u.x), mix(gdot(i, f, vec3(0, 1, 1)), gdot(i, f, vec3(1, 1, 1)), u.x), u.y), u.z);
}
// fp: a baked texel's width in p's own units (0: no limit). Layer k's features are 2^-k wide; those under two texels fade
// out but keep their share of the total, as a bake's averaging flattens them, and aren't worked out at all.
float fbmCapped(vec3 p, float detail, float rough, float fp) {
    float sum = 0.0, amp = 1.0, norm = 0.0;
    float keep = fp > 0.0 ? log2(0.5 / fp) : 16.0; // layers up to this one are whole
    int n = int(clamp(detail, 0.0, 15.0));
    for (int k = 0; k <= n; ++k) {
        float w = clamp(keep - float(k) + 1.0, 0.0, 1.0);
        if (w > 0.0) sum += w * amp * gnoise(p);
        norm += amp; amp *= clamp(rough, 0.0, 1.0); p *= 2.0;
    }
    float rest = fract(clamp(detail, 0.0, 15.0)), w = clamp(keep - float(n), 0.0, 1.0);
    if (rest > 0.0) { if (w > 0.0) sum += w * rest * amp * gnoise(p); norm += rest * amp; }
    return 0.5 + 0.75 * sum / max(norm, 1e-6);
}
float fbm(vec3 p, float detail, float rough) { return fbmCapped(p, detail, rough, 0.0); }
float maxAbs3(vec3 v) { vec3 a = abs(v); return max(a.x, max(a.y, a.z)); }
float noiseFac(vec3 p, float detail, float rough, float distortion, float fp) {
    if (distortion != 0.0) p += vec3(gnoise(p + vec3(13.5, 7.1, 2.3)), gnoise(p + vec3(3.7, 19.2, 5.9)), gnoise(p + vec3(8.8, 1.4, 23.6))) * distortion;
    return clamp(fbmCapped(p, detail, rough, fp), 0.0, 1.0);
}
void voronoiF1(vec3 p, float randomness, out float dist, out vec3 color, out vec3 pos) {
    vec3 i = floor(p), f = fract(p);
    dist = 1e9; color = vec3(0.0); pos = vec3(0.0);
    for (int z = -1; z <= 1; ++z) for (int y = -1; y <= 1; ++y) for (int x = -1; x <= 1; ++x) {
        vec3 o = vec3(float(x), float(y), float(z));
        vec3 h = hash33(i + o);
        vec3 r = o + h * randomness - f;
        float d = length(r);
        if (d < dist) { dist = d; color = i + o; pos = i + o + h * randomness; }
    }
    color = hash33(color + vec3(31.0, 17.0, 7.0)); // the nearest cell's, worked out once
}
// Water Streaks. A point's water comes from straight up its surface, so streakLip walks there to the first edge water
// spills over. Two rays a step, both along the surface: one just under it (e deep), which comes out of the part where
// the surface turns away, and one just above it, which meets a wall where the surface turns in. The angle turned at the
// way out tells a dripping edge from a soft bend, which is walked over, as an inside corner is. A level surface ends the
// walk: no water runs to the point from there. e also decides which rounds count as edges: a fillet of a few e does.
bool streakLip(vec3 P, vec3 N, vec3 up, float reach, float e, float angle, out vec3 lip, out float dist, out float feed) {
    lip = P; dist = 0.0; feed = 0.0;
    if (nodeCount == 0) return false;
    vec3 front = N;
    float creep = -1.0; // where the walk went under a level overhang, if it did
    // The reach ends the walk. Each fillet on the way takes several steps, so a small cap on them cut stains off in the
    // middle of one; this one only stops a walk that no longer advances.
    int stuck = 0;
    for (int i = 0; i < 96 && stuck < 4; ++i) {
        vec3 U = up - N * dot(up, N);
        float steep = length(U), left = reach - dist;
        if (steep >= 0.08) front = N;
        else {
            // Under a level overhang water creeps back from its outer edge, less the deeper it is: the walk goes out there.
            if (dot(N, up) > 0.0 || i == 0) return false;
            U = front - N * dot(front, N);
            steep = length(U);
            if (steep < 0.08) return false;
            if (creep < 0.0) creep = dist;
            left = min(left, creep + 0.25 * reach - dist);
        }
        if (left <= 0.0) return false;
        U /= steep;
        float tOut, tIn; int kOut, kIn; vec2 bOut, bIn;
        bool wall = trace(P + N * e, U, left, false, tOut, kOut, bOut);
        bool leaves = trace(P - N * e, U, wall ? tOut : left, false, tIn, kIn, bIn);
        if (!wall && !leaves) return false;
        int k = leaves ? kIn : kOut; vec2 bc = leaves ? bIn : bOut; float t = leaves ? tIn : tOut;
        vec3 M = tris[k].n0.xyz * (1.0 - bc.x - bc.y) + tris[k].n1.xyz * bc.x + tris[k].n2.xyz * bc.y;
        if (dot(M, M) < 1e-20) return false;
        M = normalize(M);
        dist += t;
        stuck = t < 0.05 * e ? stuck + 1 : 0;
        if (!leaves) { P += N * e + U * t; N = M; continue; }
        if (dot(M, U) <= 0.0) { P += U * (t + e); dist += e; continue; } // into another body, not out of this one
        float turn = 180.0 + degrees(acos(clamp(dot(N, M), -1.0, 1.0)));
        if (turn >= angle) {
            vec3 past = P + U * (t + e); float ts; int ks; vec2 bs;
            if (trace(past + N * 2.0 * e, -N, 2.5 * e, true, ts, ks, bs)) { P = past; dist += e; continue; } // another body flush above
            lip = P + U * t;
            // What lies past the edge: water comes if it is level or slopes toward the edge, not if it slopes away.
            vec3 W = M * dot(N, M) - N;
            float w = length(W);
            feed = (w > 1e-5 ? smoothstep(-0.35, -0.02, dot(up, W / w)) : 1.0) * mix(0.6, 1.0, clamp((turn - angle) / 45.0, 0.0, 1.0));
            if (creep >= 0.0) feed *= 0.9 * clamp(1.0 - (dist - creep) / (0.25 * reach), 0.0, 1.0);
            return feed > 0.0;
        }
        P += U * t - N * e; N = M;
    }
    return false;
}
// The stain at P under its edge, 0 to 1; lengths in the scene's meters. Every point under the same spot of the edge reads
// the same random numbers, those of that spot, which is what makes the streaks run straight down and over later faces.
float streakEdges(vec3 P, vec3 N, vec3 up, float len, float wid, float amount, float angle) {
    if (!(len > 0.0) || !(wid > 0.0) || !(amount > 0.0)) return 0.0;
    vec3 lip; float dist, feed;
    if (!streakLip(P, N, up, len, 0.02 * wid, angle, lip, dist, feed)) return 0.0;
    vec3 wander = vec3(gnoise(P / (wid * 5.0) + 3.7), gnoise(P / (wid * 5.0) + 11.3), gnoise(P / (wid * 5.0) + 23.9));
    vec3 q = lip / wid + (wander - up * dot(wander, up)) * 0.35 + 0.37;
    float where = 0.5 * fbm(q * 0.17, 1.0, 0.5) + 0.5 * fbm(q * 0.6 + 7.3, 2.0, 0.55);
    float t = mix(0.72, 0.3, amount);
    float stain = smoothstep(t - 0.05, t + 0.09, where);
    float run = len * mix(0.3, 1.0, smoothstep(0.34, 0.6, fbm(q * 0.4 + 17.1, 2.0, 0.6))) * mix(0.3, 1.0, stain);
    float fade = clamp(1.0 - dist / run, 0.0, 1.0);
    float lines = mix(0.6, 1.0, smoothstep(0.35, 0.62, fbm(q * 3.1 + 31.7, 2.0, 0.6)));
    float patches = mix(0.75, 1.0, smoothstep(0.35, 0.6, fbm(P / (wid * 0.5) + 5.1, 3.0, 0.6)));
    return clamp(stain * smoothstep(0.0, 0.55, fade) * mix(0.55, 1.0, fade) * lines * patches * feed, 0.0, 1.0);
}
// Streaks that start anywhere on a steep face: columns of random cells across the flow, each cut into lengths that
// hold a streak or don't. No rays: only the point and its slope.
float streakLeaks(vec3 P, vec3 N, vec3 up, float len, float wid, float amount) {
    vec3 U = up - N * dot(up, N);
    float steep = length(U);
    if (steep < 0.15 || !(len > 0.0) || !(wid > 0.0) || !(amount > 0.0)) return 0.0;
    U /= steep;
    vec3 side = P - U * dot(P, U);
    float wobble = gnoise(P / (wid * 3.0) + 41.3);
    vec3 q = side / (wid * 1.5) + cross(U, N) * wobble * 0.3 + 0.37, color, at; float d;
    voronoiF1(q, 1.0, d, color, at);
    float h = dot(P, U) / len + color.x * 7.0, down = 1.0 - fract(h);
    vec3 r = hash33(vec3(color.yz * 4096.0, floor(h)));
    if (r.x >= amount) return 0.0;
    float a = down / mix(0.2, 0.85, r.y);
    if (a >= 1.0) return 0.0;
    float w = mix(0.22, 0.5, r.z) * mix(1.0, 0.6, a);
    float across = 1.0 - smoothstep(0.25 * w, w, d);
    float lines = mix(0.65, 1.0, smoothstep(0.35, 0.62, fbm(q * 4.0 + 31.7, 2.0, 0.6)));
    return across * smoothstep(0.0, 0.04, a) * pow(1.0 - a, 1.2) * lines * smoothstep(0.15, 0.6, steep);
}
// The edge stain by its slot, which the normal view keeps per pixel with Edge Wear's values; everywhere else worked out.
#ifndef EDGE_CACHE
float streakEdgesAt(int slot, vec3 P, vec3 N, vec3 up, float len, float wid, float amount, float angle) { return streakEdges(P, N, up, len, wid, amount, angle); }
#endif
// Distance to the nearest border between two cells, as Blender's Distance to Edge: the nearest point first, then the
// distance to each bisecting plane with its neighbors.
float voronoiEdge(vec3 p, float randomness) {
    vec3 i = floor(p), f = fract(p), near = vec3(0.0), nearO = vec3(0.0);
    float best = 1e9;
    for (int z = -1; z <= 1; ++z) for (int y = -1; y <= 1; ++y) for (int x = -1; x <= 1; ++x) {
        vec3 o = vec3(float(x), float(y), float(z));
        vec3 r = o + hash33(i + o) * randomness - f;
        float d = dot(r, r);
        if (d < best) { best = d; near = r; nearO = o; }
    }
    float edge = 1e9;
    for (int z = -1; z <= 1; ++z) for (int y = -1; y <= 1; ++y) for (int x = -1; x <= 1; ++x) {
        vec3 o = nearO + vec3(float(x), float(y), float(z));
        vec3 r = o + hash33(i + o) * randomness - f;
        vec3 between = r - near;
        if (dot(between, between) > 1e-6) edge = min(edge, dot(0.5 * (near + r), normalize(between)));
    }
    return edge;
}
mat3 eulerXYZ(vec3 r) {
    float cx = cos(r.x), sx = sin(r.x), cy = cos(r.y), sy = sin(r.y), cz = cos(r.z), sz = sin(r.z);
    mat3 X = mat3(1, 0, 0, 0, cx, sx, 0, -sx, cx), Y = mat3(cy, 0, -sy, 0, 1, 0, sy, 0, cy), Z = mat3(cz, sz, 0, -sz, cz, 0, 0, 0, 1);
    return Z * Y * X;
}
float safeDiv(float a, float b) { return b != 0.0 ? a / b : 0.0; }
float safePow(float a, float b) { return a >= 0.0 ? pow(a, b) : (fract(b) == 0.0 ? (mod(b, 2.0) == 0.0 ? 1.0 : -1.0) * pow(-a, b) : 0.0); }
float safeMod(float a, float b) { return b != 0.0 ? a - b * trunc(a / b) : 0.0; }
// Image Texture: pixels packed RGBA8 in imgPix, each image's (offset, width, height) in imgInfo; rows from the top.
vec4 imageTexel(ivec4 info, int x, int y) {
    x = ((x % info.y) + info.y) % info.y;
    y = ((y % info.z) + info.z) % info.z;
    return unpackUnorm4x8(imgPix[info.x + y * info.y + x]);
}
vec4 imageTex(int img, vec2 uv) {
    if (img < 0 || img >= imgInfo.length() || imgInfo[img].y <= 0) return vec4(1.0, 0.0, 1.0, 1.0); // magenta: no image
    ivec4 info = imgInfo[img];
    vec2 p = vec2(uv.x * float(info.y), (1.0 - uv.y) * float(info.z)) - 0.5;
    ivec2 i = ivec2(floor(p));
    vec2 f = p - floor(p);
    return mix(mix(imageTexel(info, i.x, i.y), imageTexel(info, i.x + 1, i.y), f.x), mix(imageTexel(info, i.x, i.y + 1), imageTexel(info, i.x + 1, i.y + 1), f.x), f.y);
}
vec3 srgbToLinear(vec3 c) { return mix(c / 12.92, pow((c + 0.055) / 1.055, vec3(2.4)), step(vec3(0.04045), c)); }
vec3 overlayMix(vec3 a, vec3 b) { return mix(2.0 * a * b, 1.0 - 2.0 * (1.0 - a) * (1.0 - b), step(0.5, a)); }
)";

// The rest of the helpers (a string of its own: the compiler limits one's length).
const char* const kNodePrelude2 = R"(
// What the piece being shaded is, set by the host before nodeMaterial(): its own random number, and the axis it is
// longest along (0 to 2). One number carries both: axis * 1000 + random in thousandths.
vec2 nodePiece = vec2(0.0);
void setPiece(float code) { float axis = floor((code + 0.5) / 1000.0); nodePiece = vec2((code - axis * 1000.0) / 1000.0, axis); }
// Streaks from a mask (Water Streaks' Source): the mask is read at heights fixed in space straight uphill of the point,
// so every point of a column reads the same spots and a streak neither repeats its patch nor swims. This gives the
// column: the way up, the distance to its first height and between them, how far it runs, and how much each spot gives.
bool sourceColumn(vec3 P, vec3 N, vec3 up, float len, float wid, out vec3 U, out float first, out float apart, out float run, out float gives) {
    U = up - N * dot(up, N);
    float steep = length(U);
    first = apart = run = gives = 0.0;
    if (steep < 0.15 || !(len > 0.0) || !(wid > 0.0)) return false;
    U /= steep;
    float rise = len / 28.0, z = dot(P, up);
    apart = rise / steep;
    first = (ceil(z / rise) * rise - z) / steep;
    vec3 q = (P - U * dot(P, U)) / wid + U * dot(P, U) / len * 0.6 + 0.37;
    float broad = fbm(q * 0.45, 1.0, 0.5), thin = fbm(q * 2.3 + 31.7, 2.0, 0.6);
    run = len * mix(0.18, 1.0, smoothstep(0.32, 0.68, 0.6 * broad + 0.4 * thin));
    gives = mix(0.12, 0.6, smoothstep(0.34, 0.62, 0.5 * broad + 0.5 * thin)) * smoothstep(0.15, 0.6, steep);
    return true;
}
// Wood Knots. Knots are balls in random cells, three times as long along the grain as across, so any face that cuts one
// shows a knot, whatever the piece's shape. Near a knot the coordinates across the grain are pulled toward its middle,
// as water parts round a stone: fully at its outline, which so reads one single value, and the grain's lines, which
// follow equal values, can only run round it. Weights that grow without limit at each outline keep that exact where
// several knots are close.
void woodKnots(vec3 P, vec3 N, float spacing, float size, float amount, int option, out vec3 bent, out float knot, out float near, out vec3 dir) {
    int axis = option == 0 ? int(nodePiece.y + 0.5) : option - 1;
    vec3 p = axis == 0 ? P : axis == 1 ? P.yzx : P.zxy, n = axis == 0 ? N : axis == 1 ? N.yzx : N.zxy;
    bent = p; knot = 0.0; near = 0.0; dir = vec3(1.0, 0.0, 0.0);
    if (!(spacing > 0.0) || !(size > 0.0) || !(amount > 0.0)) return;
    float R = min(size, 0.35 * spacing), best = 1e9, sum = 0.0;
    vec3 cell = spacing * vec3(3.0, 1.0, 1.0), at = floor(p / cell);
    vec2 pull = vec2(0.0);
    for (int z = -1; z <= 1; ++z) for (int y = -1; y <= 1; ++y) for (int x = -1; x <= 1; ++x) {
        vec3 c = at + vec3(float(x), float(y), float(z)), k = hash33(c + vec3(57.0, 11.0, 83.0));
        if (k.x >= amount) continue;
        vec3 d = p - (c + hash33(c + 101.0)) * cell;
        float L = length(d / cell);
        if (L >= 1.0) continue; // out of its reach, which never passes the next cell
        float r = R * mix(0.35, 1.0, k.y);
        vec3 e = vec3(d.x / 1.3, d.yz) / r;
        float rho = max(length(e), 1e-4);
        rho *= 1.0 + 0.3 * gnoise(e / rho * 1.4 + k * 50.0); // not quite round
        if (rho < best) {
            best = rho; knot = max(1.0 - rho, 0.0);
            vec3 flat_ = e - n * dot(e, n);
            dir = (dot(flat_, flat_) > 1e-12 ? normalize(flat_) : vec3(1.0, 0.0, 0.0)) + floor(k * 40.0);
        }
        float out_ = rho > 1.0 ? length(vec3(d.x / 3.5, d.yz)) / r * (1.0 - 1.0 / rho) : 0.0; // 0 at the outline
        float past = rho > 1.0 ? clamp((L - L / rho) / max(1.0 - L / rho, 1e-4), 0.0, 1.0) : 0.0;
        float g = (1.0 - past * past) * (1.0 - past * past) / ((1.0 + out_) * (1.0 + out_));
        float w = g / max(1.0 - g, 1e-4);
        pull += d.yz * w; sum += w; near = max(near, g);
    }
    bent.yz -= pull / (1.0 + sum);
}
// Scratches: thin discs turned every way in random cells. A disc cuts any surface in a line, so no shape needs its own
// layout; the line's width is measured on the surface, and discs lying nearly flat on it leave none.
void scratchLines(vec3 P, vec3 N, float len, float wid, float amount, out float fac, out float pick) {
    fac = 0.0; pick = 0.0;
    if (!(len > 0.0) || !(wid > 0.0) || !(amount > 0.0)) return;
    // Discs half a cell in radius only reach the eight nearest cells; two sets of them, one shifted, make up the count.
    for (int i = 0; i < 16; ++i) {
        float set = float(i >> 3);
        vec3 q = P / len + set * vec3(0.37, 0.61, 0.83), o = vec3(float(i & 1), float((i >> 1) & 1), float((i >> 2) & 1));
        vec3 c = floor(q - 0.5) + o, d = q - (c + hash33(c + 19.0 + set * 311.0));
        if (dot(d, d) >= 0.25) continue;
        vec3 k = hash33(c + vec3(71.0, 5.0, 37.0) + set * 173.0);
        if (k.x >= amount) continue;
        float r = 2.0 * length(d) / mix(0.35, 1.0, k.y * k.y);
        if (r >= 1.0) continue;
        vec3 a = normalize(hash33(c + vec3(3.0, 91.0, 47.0) + set * 97.0) - 0.5 + 1e-4);
        float s = sqrt(max(1.0 - dot(a, N) * dot(a, N), 0.0));
        // A disc is a scuff: parallel scratches a few per cent of the length apart, each its own place, length and depth.
        float along = dot(d, normalize(cross(a, N) + 1e-5)), across = dot(d, a) + (k.z - 0.5) * 0.25 * dot(d, d); // slightly curved
        float pitch = 0.055, line = floor(across / pitch);
        vec3 h = hash33(c + vec3(line * 7.0 + 11.0, line * 3.0 + set * 29.0, 59.0 - line));
        float reach = mix(0.08, 0.45, h.y * h.y), end = 1.0 - abs(along - (h.x - 0.5) * 0.5) / reach;
        if (end <= 0.0) continue;
        float w = 0.5 * wid / len * mix(0.3, 1.0, h.z * h.z) * sqrt(end) * smoothstep(1.0, 0.7, r) * smoothstep(0.25, 0.45, s);
        if (w <= 0.0) continue;
        float f = 1.0 - smoothstep(0.15 * w, w, abs(across - (line + 0.3 + 0.4 * fract(h.x * 17.0)) * pitch) / s);
        if (f > fac) { fac = f; pick = h.y; }
    }
}
)";

struct Shared {
    const Part& part;
    std::vector<float>& params;
    std::map<std::string, int> slots; // "graph:node:input" -> where its value sits in params
    std::vector<std::string>& errors;
    std::string helpers;              // height functions for Bump, before the graphs' own
    std::vector<std::string>* images = nullptr;
    std::map<int, int> edgeSlots;     // per graph, how many Edge Wear nodes it has numbered
};

std::string num(float v) {
    char buf[32];
    std::snprintf(buf, sizeof buf, "%.9g", v);
    std::string s = buf;
    if (s.find_first_of(".eEn") == std::string::npos) s += ".0"; // GLSL wants a float literal
    return s;
}

struct Gen {
    Shared& sh;
    const ShaderGraph& g;
    int gi;
    std::string prefix; // keeps the variable names of a height function apart from the graph's own
    std::ostringstream body;
    std::map<std::string, std::string> outs; // "node:socket" -> its variable
    std::set<int> making;
    Gen(Shared& s, const ShaderGraph& graph, int index, std::string pre) : sh(s), g(graph), gi(index), prefix(std::move(pre)) {}

    static std::string convert(const std::string& e, SocketKind from, SocketKind to) {
        if (from == to) return e;
        if (from == SocketKind::Float) return "vec3(" + e + ")";
        if (to == SocketKind::Float) return from == SocketKind::Color ? "dot(" + e + ", vec3(0.2126, 0.7152, 0.0722))" : "dot(" + e + ", vec3(1.0 / 3.0))";
        return e; // color and vector are both vec3
    }
    static const char* glslType(SocketKind k) { return k == SocketKind::Float ? "float" : k == SocketKind::Shader ? "Bsdf" : "vec3"; }

    // An unlinked input's value, from the parameter buffer.
    std::string param(const ShaderNode& n, const SocketDef& s) {
        const std::string key = std::to_string(gi) + ":" + std::to_string(n.id) + ":" + s.name;
        auto it = sh.slots.find(key);
        int at;
        if (it != sh.slots.end()) at = it->second;
        else {
            at = (int)sh.params.size();
            sh.slots[key] = at;
            std::array<float, 3> v = shaderInputValue(n, s);
            auto e = n.exprs.find(s.name);
            if (e != n.exprs.end() && !e->second.empty() && s.kind == SocketKind::Float) {
                double out = 0;
                std::string why;
                if (evaluateWithIndex(sh.part, e->second, 0, out, &why)) v = {(float)out, (float)out, (float)out};
                else sh.errors.push_back(std::string(s.name) + " = " + e->second + ": " + why);
            }
            if (s.kind == SocketKind::Float) sh.params.push_back(std::clamp(v[0], s.lo, s.hi));
            else for (int k = 0; k < 3; ++k) sh.params.push_back(v[k]);
        }
        if (s.kind == SocketKind::Float) return "prm[" + std::to_string(at) + "]";
        return "vec3(prm[" + std::to_string(at) + "], prm[" + std::to_string(at + 1) + "], prm[" + std::to_string(at + 2) + "])";
    }
    // An input as an expression of the wanted kind: what's linked to it, else its own value or its implicit default.
    std::string input(const ShaderNode& n, const char* name, SocketKind want) {
        const NodeDef* d = shaderNodeDef(n.type);
        const SocketDef* s = d ? shaderSocket(*d, name, false) : nullptr;
        if (!s) return want == SocketKind::Shader ? "b0" : want == SocketKind::Float ? "0.0" : "vec3(0.0)";
        if (const ShaderLink* l = shaderLinkInto(g, n.id, name)) {
            const ShaderNode* from = findShaderNode(g, l->from);
            const NodeDef* fd = from ? shaderNodeDef(from->type) : nullptr;
            const SocketDef* fs = fd ? shaderSocket(*fd, l->fromSocket, true) : nullptr;
            if (fs && (fs->kind == SocketKind::Shader) == (want == SocketKind::Shader)) {
                const std::string var = output(*from, l->fromSocket);
                if (!var.empty()) return convert(var, fs->kind, want);
            }
        }
        if (s->kind == SocketKind::Shader) return "b0";
        if (!s->editable) return convert(std::string(s->name) == "Normal" ? "N" : n.type == "image" ? "vec3(UV, 0.0)" : "P", SocketKind::Vector, want);
        return convert(param(n, *s), s->kind, want);
    }
    // How fast a vector input moves per unit of the part's own, as GLSL, for textures leaving out detail finer than a
    // baked texel (nodeTexel). "0.0" where it can't be known (UVs, built vectors): then nothing is left out, never too much.
    std::string stretch(const ShaderNode& n, const char* name) {
        const ShaderLink* l = shaderSourceInto(g, n.id, name);
        if (!l) { // the position itself, or a value of its own, which doesn't move at all
            const NodeDef* d = shaderNodeDef(n.type);
            const SocketDef* s = d ? shaderSocket(*d, name, false) : nullptr;
            return s && !s->editable && n.type != "image" && std::string(name) != "Normal" ? "1.0" : "0.0";
        }
        const ShaderNode* from = findShaderNode(g, l->from);
        if (!from || output(*from, l->fromSocket).empty()) return "0.0";
        const std::string& t = from->type;
        if (t == "texcoord") return l->fromSocket == "Object" ? "1.0" : "0.0";
        if (t == "knots") return l->fromSocket == "Vector" ? "1.0" : "0.0"; // the position, bent round knots
        if (t == "mapping") {
            const std::string s = input(*from, "Scale", SocketKind::Vector);
            return "(" + stretch(*from, "Vector") + " * maxAbs3(" + s + "))";
        }
        if (t == "vectormath" && l->fromSocket == "Vector") {
            if (from->option == 0 || from->option == 1) return "max(" + stretch(*from, "A") + ", " + stretch(*from, "B") + ")";
            if (from->option == 4) return "(" + stretch(*from, "A") + " * abs(" + input(*from, "Scale", SocketKind::Float) + "))";
        }
        return "0.0";
    }
    std::string var(const ShaderNode& n, int k) { return prefix + "v" + std::to_string(gi) + "_" + std::to_string(n.id) + "_" + std::to_string(k); }
    // The node's output as a variable, writing the node's code the first time.
    std::string output(const ShaderNode& n, const std::string& socket) {
        const std::string key = std::to_string(n.id) + ":" + socket;
        if (!outs.count(key)) {
            if (making.count(n.id)) return ""; // a loop, which linking refuses; nothing rather than hang
            making.insert(n.id);
            write(n);
            making.erase(n.id);
        }
        auto it = outs.find(key);
        return it != outs.end() ? it->second : "";
    }
    void declare(const ShaderNode& n, int k, const std::string& value) {
        const NodeDef* d = shaderNodeDef(n.type);
        const std::string v = var(n, k);
        body << "    " << glslType(d->outputs[k].kind) << " " << v << " = " << value << ";\n";
        outs[std::to_string(n.id) + ":" + d->outputs[k].name] = v;
    }
    void write(const ShaderNode& n) {
        const NodeDef* d = shaderNodeDef(n.type);
        if (!d || d->outputs.empty()) return;
        const SocketKind Fk = SocketKind::Float, Ck = SocketKind::Color, Vk = SocketKind::Vector, Sk = SocketKind::Shader;
        auto in = [&](const char* name, SocketKind k) { return input(n, name, k); };
        const std::string t = n.type;
        const int op = n.option;
        if (t == "principled") {
            const std::string v = var(n, 0);
            const std::string base = in("Base Color", Ck), metal = in("Metallic", Fk), rough = in("Roughness", Fk), spec = in("Specular", Fk), ior = in("IOR", Fk),
                              trans = in("Transmission", Fk), emit = in("Emission", Ck), strength = in("Emission Strength", Fk), normal = in("Normal", Vk);
            body << "    Bsdf " << v << " = b0;\n";
            body << "    " << v << ".base = max(" << base << ", vec3(0.0)); " << v << ".metal = clamp(" << metal << ", 0.0, 1.0); " << v << ".rough = clamp(" << rough
                 << ", 0.0, 1.0);\n";
            body << "    " << v << ".spec = max(" << spec << ", 0.0); " << v << ".ior = max(" << ior << ", 1.0); " << v << ".trans = clamp(" << trans << ", 0.0, 1.0);\n";
            body << "    " << v << ".emit = max(" << emit << ", vec3(0.0)) * max(" << strength << ", 0.0); " << v << ".N = normalize(" << normal << ");\n";
            outs[std::to_string(n.id) + ":BSDF"] = v;
        } else if (t == "glass") {
            const std::string v = var(n, 0), c = in("Color", Ck), rough = in("Roughness", Fk), ior = in("IOR", Fk), normal = in("Normal", Vk);
            // Squared: the base color is for in and out together, this one for each.
            body << "    Bsdf " << v << " = b0;\n";
            body << "    " << v << ".base = max(" << c << ", vec3(0.0)); " << v << ".base *= " << v << ".base; " << v << ".metal = 0.0; " << v << ".rough = clamp(" << rough << ", 0.0, 1.0);\n";
            body << "    " << v << ".spec = 0.5; " << v << ".ior = max(" << ior << ", 1.0); " << v << ".trans = 1.0; " << v << ".emit = vec3(0.0); " << v << ".N = normalize(" << normal << ");\n";
            outs[std::to_string(n.id) + ":BSDF"] = v;
        } else if (t == "emission") {
            const std::string v = var(n, 0), c = in("Color", Ck), s = in("Strength", Fk);
            body << "    Bsdf " << v << " = b0;\n";
            body << "    " << v << ".base = vec3(0.0); " << v << ".metal = 0.0; " << v << ".spec = 0.0; " << v << ".trans = 0.0; " << v << ".emit = max(" << c
                 << ", vec3(0.0)) * max(" << s << ", 0.0);\n";
            outs[std::to_string(n.id) + ":Emission"] = v;
        } else if (t == "mixshader") {
            const std::string f = in("Fac", Fk), a = in("Shader A", Sk), b = in("Shader B", Sk);
            declare(n, 0, "rnd() < clamp(" + f + ", 0.0, 1.0) ? " + b + " : " + a);
        } else if (isReroute(t)) outs[std::to_string(n.id) + ":" + d->outputs[0].name] = in("Input", d->outputs[0].kind); // no code of its own: the shader would compile again for the same picture
        else if (t == "value") declare(n, 0, in("Value", Fk));
        else if (t == "rgb") declare(n, 0, in("Color", Ck));
        else if (t == "image") {
            int index = -1;
            if (!n.file.empty()) {
                auto it = std::find(sh.images->begin(), sh.images->end(), n.file);
                index = int(it - sh.images->begin());
                if (it == sh.images->end()) sh.images->push_back(n.file);
            }
            const std::string vec = in("Vector", Vk), px = var(n, 9);
            // Without a file, imageTex's magenta written out: a constant -1 index fails to compile, even behind its check.
            if (index < 0) body << "    vec4 " << px << " = vec4(1.0, 0.0, 1.0, 1.0);\n";
            else body << "    vec4 " << px << " = imageTex(" << index << ", " << vec << ".xy);\n";
            declare(n, 0, op == 1 ? px + ".rgb" : "srgbToLinear(" + px + ".rgb)");
            declare(n, 1, px + ".a");
        } else if (t == "texcoord") { declare(n, 0, "P"); declare(n, 1, "vec3(UV, 0.0)"); declare(n, 2, "N"); }
        else if (t == "edge") {
            const std::string e = var(n, 9), normal = in("Normal", Vk), radius = in("Radius", Fk);
            const int slot = sh.edgeSlots[gi]++;
            body << "    vec2 " << e << " = edgeWearAt(" << slot << ", P / unitScale, normalize(" << normal << "), " << radius << " / unitScale);\n";
            declare(n, 0, e + ".x");
            declare(n, 1, e + ".y");
        } else if (t == "streaks") {
            static const char* ups[] = {"vec3(0.0, 0.0, 1.0)", "vec3(0.0, 1.0, 0.0)", "vec3(1.0, 0.0, 0.0)"};
            const std::string nv = var(n, 5), len = var(n, 6), wid = var(n, 7), up = ups[std::clamp(op, 0, 2)];
            const std::string normal = in("Normal", Vk), length = in("Length", Fk), width = in("Width", Fk), amount = in("Amount", Fk), angle = in("Edge Angle", Fk), leaks = in("Leaks", Fk);
            // Inside a Bump's height function it is worked out at each shifted point: the kept values are a pixel apart,
            // too coarse for a slope, so it takes a slot that is never kept.
            const int slot = prefix.empty() ? sh.edgeSlots[gi]++ : 99;
            body << "    vec3 " << nv << " = normalize(" << normal << "); float " << len << " = " << length << " / unitScale, " << wid << " = " << width << " / unitScale;\n";
            declare(n, 1, "streakEdgesAt(" + std::to_string(slot) + ", P / unitScale, " + nv + ", " + up + ", " + len + ", " + wid + ", " + amount + ", " + angle + ")");
            declare(n, 2, "streakLeaks(P / unitScale, " + nv + ", " + up + ", " + len + ", " + wid + ", " + leaks + ")");
            const std::string from = var(n, 3);
            body << "    float " << from << " = 0.0;\n";
            outs[std::to_string(n.id) + ":From Source"] = from;
            if (shaderLinkInto(g, n.id, "Source")) {
                // The mask again uphill of this point, from a function of its own, as Bump's height. An Edge Wear in it
                // reads 0 there: edges drip through Under Edges, and probing at every step would cost hundreds of rays.
                const std::string fn = "source" + std::to_string(gi) + "_" + prefix + std::to_string(n.id), k = prefix + "s" + std::to_string(n.id) + "_";
                Gen h{sh, g, gi, k};
                for (const ShaderNode& u : g.nodes) if (u.type == "edge") for (const char* socket : {"Convex", "Concave"}) h.outs[std::to_string(u.id) + ":" + socket] = "0.0";
                const std::string hv = h.input(n, "Source", Fk);
                sh.helpers += "float " + fn + "(vec3 P, vec3 N, vec3 V, vec2 UV) {\n    Bsdf b0;\n" + h.body.str() + "    return " + hv + ";\n}\n";
                body << "    vec3 " << k << "U; float " << k << "d, " << k << "apart, " << k << "run, " << k << "gives;\n";
                body << "    if (sourceColumn(P / unitScale, " << nv << ", " << up << ", " << len << ", " << wid << ", " << k << "U, " << k << "d, " << k << "apart, " << k << "run, " << k << "gives)) {\n"
                     << "        float dry = 1.0;\n"
                     << "        for (int i = 0; i < 200 && " << k << "d < " << k << "run; ++i, " << k << "d += " << k << "apart) {\n"
                     << "            float left = 1.0 - " << k << "d / " << k << "run;\n"
                     << "            dry *= 1.0 - " << k << "gives * left * sqrt(left) * clamp(" << fn << "(P + " << k << "U * " << k << "d * unitScale, " << nv << ", V, UV), 0.0, 1.0);\n"
                     << "        }\n        " << from << " = 1.0 - dry;\n    }\n";
            }
            declare(n, 0, "1.0 - (1.0 - " + var(n, 1) + ") * (1.0 - " + var(n, 2) + ") * (1.0 - " + from + ")");
        } else if (t == "fresnel") declare(n, 0, "fresnelDielectric(abs(dot(V, normalize(" + in("Normal", Vk) + "))), 1.0 / max(" + in("IOR", Fk) + ", 1.0001))");
        else if (t == "layerweight") {
            const std::string b = "clamp(" + in("Blend", Fk) + ", 0.0, 0.99999)", c = "abs(dot(V, normalize(" + in("Normal", Vk) + ")))";
            declare(n, 0, "fresnelDielectric(" + c + ", max(1.0 - " + b + ", 1e-5))");
            declare(n, 1, "1.0 - pow(" + c + ", " + b + " < 0.5 ? 2.0 * " + b + " : 0.5 / (1.0 - " + b + "))");
        } else if (t == "noise") {
            const std::string p = var(n, 9);
            const std::string vec = in("Vector", Vk), scale = in("Scale", Fk);
            const std::string fp = var(n, 8);
            body << "    float " << fp << " = nodeTexel * " << stretch(n, "Vector") << " * abs(" << scale << ");\n";
            const std::string args = in("Detail", Fk) + ", " + in("Roughness", Fk) + ", " + in("Distortion", Fk) + ", " + fp;
            body << "    vec3 " << p << " = " << vec << " * " << scale << ";\n";
            declare(n, 0, "noiseFac(" + p + ", " + args + ")");
            declare(n, 1, "vec3(" + var(n, 0) + ", noiseFac(" + p + " + vec3(17.3, 5.1, 9.7), " + args + "), noiseFac(" + p + " + vec3(4.2, 23.9, 1.3), " + args + "))");
        } else if (t == "voronoi") {
            const std::string d0 = var(n, 0), c1 = var(n, 1), p2 = var(n, 2), s = var(n, 9);
            const std::string scale = in("Scale", Fk), vec = in("Vector", Vk), random = in("Randomness", Fk);
            body << "    float " << s << " = " << scale << ";\n";
            body << "    float " << d0 << "; vec3 " << c1 << ", " << p2 << ";\n";
            body << "    voronoiF1(" << vec << " * " << s << ", clamp(" << random << ", 0.0, 1.0), " << d0 << ", " << c1 << ", " << p2 << ");\n";
            body << "    " << p2 << " /= (" << s << " != 0.0 ? " << s << " : 1.0);\n";
            if (op == 1) // Distance to Edge: to the nearest border instead of the cell's point; Color and Position stay the cell's
                body << "    " << d0 << " = voronoiEdge(" << vec << " * " << s << ", clamp(" << random << ", 0.0, 1.0));\n";
            outs[std::to_string(n.id) + ":Distance"] = d0;
            outs[std::to_string(n.id) + ":Color"] = c1;
            outs[std::to_string(n.id) + ":Position"] = p2;
        } else if (t == "checker") {
            const std::string q = var(n, 9);
            const std::string vec = in("Vector", Vk), scale = in("Scale", Fk);
            body << "    vec3 " << q << " = floor(" << vec << " * " << scale << " + 1e-5);\n";
            declare(n, 1, "1.0 - mod(" + q + ".x + " + q + ".y + " + q + ".z, 2.0)");
            declare(n, 0, "mix(" + in("Color2", Ck) + ", " + in("Color1", Ck) + ", " + var(n, 1) + ")");
        } else if (t == "wave") {
            const std::string q = var(n, 9), w = var(n, 8);
            const std::string vec = in("Vector", Vk), scale = in("Scale", Fk), distortion = in("Distortion", Fk), detail = in("Detail", Fk);
            body << "    vec3 " << q << " = " << vec << " * " << scale << ";\n";
            body << "    float " << w << " = " << (op == 1 ? "length(" + q + ") * 20.0" : "(" + q + ".x + " + q + ".y + " + q + ".z) * 10.0") << ";\n";
            body << "    " << w << " += " << distortion << " * (fbmCapped(" << q << ", " << detail << ", 0.5, nodeTexel * " << stretch(n, "Vector") << " * abs(" << scale
                 << ")) * 2.0 - 1.0);\n";
            declare(n, 1, "0.5 + 0.5 * sin(" + w + " - PI * 0.5)");
            declare(n, 0, "vec3(" + var(n, 1) + ")");
        } else if (t == "gradient") {
            const std::string q = var(n, 9);
            const std::string vec = in("Vector", Vk);
            body << "    vec3 " << q << " = " << vec << ";\n";
            static const char* forms[] = {"%s.x", "max(%s.x, 0.0) * max(%s.x, 0.0)", "max(1.0 - length(%s), 0.0)", "atan(%s.y, %s.x) / (2.0 * PI) + 0.5"};
            std::string f = forms[std::clamp(op, 0, 3)];
            for (size_t at; (at = f.find("%s")) != std::string::npos;) f.replace(at, 2, q);
            declare(n, 1, "clamp(" + f + ", 0.0, 1.0)");
            declare(n, 0, "vec3(" + var(n, 1) + ")");
        } else if (t == "mixcolor") {
            const std::string f = "clamp(" + in("Fac", Fk) + ", 0.0, 1.0)", a = var(n, 8), b = var(n, 9);
            const std::string ea = in("A", Ck), eb = in("B", Ck);
            body << "    vec3 " << a << " = " << ea << ", " << b << " = " << eb << ";\n";
            static const char* blends[] = {"B", "A * B", "A + B", "A - B", "1.0 - (1.0 - A) * (1.0 - B)", "min(A, B)", "max(A, B)", "abs(A - B)", "overlayMix(A, B)"};
            std::string e = blends[std::clamp(op, 0, 8)];
            std::string out;
            for (char c : e) out += c == 'A' ? a : c == 'B' ? b : std::string(1, c);
            declare(n, 0, "mix(" + a + ", " + out + ", " + f + ")");
        } else if (t == "ramp") {
            const std::string f = "clamp(" + in("Fac", Fk) + ", 0.0, 1.0)";
            // The stops' values in the parameters, sorted by position; how many there are is the code's shape.
            std::vector<std::array<float, 4>> stops = n.stops;
            std::sort(stops.begin(), stops.end(), [](const auto& a, const auto& b) { return a[0] < b[0]; });
            const std::string key = std::to_string(gi) + ":" + std::to_string(n.id) + ":#stops";
            int at;
            if (sh.slots.count(key)) at = sh.slots[key];
            else {
                at = (int)sh.params.size();
                sh.slots[key] = at;
                for (const auto& s : stops) for (float v : s) sh.params.push_back(v);
            }
            auto P = [&](int i, int c) { return "prm[" + std::to_string(at + i * 4 + c) + "]"; };
            auto col = [&](int i) { return "vec3(" + P(i, 1) + ", " + P(i, 2) + ", " + P(i, 3) + ")"; };
            const std::string v = var(n, 0), x = var(n, 9);
            body << "    float " << x << " = " << f << ";\n"; // f was worked out above
            if (stops.empty()) body << "    vec3 " << v << " = vec3(" << x << ");\n";
            else {
                body << "    vec3 " << v << " = " << col(0) << ";\n";
                for (int i = 1; i < (int)stops.size(); ++i)
                    body << "    " << v << " = mix(" << v << ", " << col(i) << ", clamp((" << x << " - " << P(i - 1, 0) << ") / max(" << P(i, 0) << " - " << P(i - 1, 0)
                         << ", 1e-6), 0.0, 1.0));\n";
            }
            outs[std::to_string(n.id) + ":Color"] = v;
        } else if (t == "invert") {
            const std::string c = var(n, 9);
            const std::string color = in("Color", Ck), f = in("Fac", Fk);
            body << "    vec3 " << c << " = " << color << ";\n";
            declare(n, 0, "mix(" + c + ", 1.0 - " + c + ", clamp(" + f + ", 0.0, 1.0))");
        } else if (t == "brightcontrast") {
            const std::string c = in("Contrast", Fk);
            declare(n, 0, "max((1.0 + " + c + ") * " + in("Color", Ck) + " + (" + in("Bright", Fk) + " - " + c + " * 0.5), vec3(0.0))");
        } else if (t == "mapping") {
            declare(n, 0, "eulerXYZ(" + in("Rotation", Vk) + " * (PI / 180.0)) * (" + in("Vector", Vk) + " * " + in("Scale", Vk) + ") + " + in("Location", Vk));
        } else if (t == "bump") {
            const std::string normal = var(n, 8);
            const std::string given = in("Normal", Vk);
            body << "    vec3 " << normal << " = normalize(" << given << ");\n";
            if (!shaderLinkInto(g, n.id, "Height")) { declare(n, 0, normal); return; }
            // The height again at two points beside this one, from a function of its own: its slope tilts the normal.
            const std::string fn = "height" + std::to_string(gi) + "_" + prefix + std::to_string(n.id);
            Gen h{sh, g, gi, prefix + "h" + std::to_string(n.id) + "_"};
            // Edge Wear counts probes, so it is flat between the steps where a probe flips: its slope is zero wherever
            // it has one. The height function takes its value from here instead of tracing it three times more.
            std::string extraParams, extraArgs;
            {
                std::vector<int> todo;
                if (const ShaderLink* l = shaderLinkInto(g, n.id, "Height")) todo.push_back(l->from);
                std::set<int> seen, edges; // edges by id: in the links' order, a reroute point would change the code
                while (!todo.empty()) {
                    const int id = todo.back();
                    todo.pop_back();
                    if (!seen.insert(id).second) continue;
                    const ShaderNode* u = findShaderNode(g, id);
                    if (!u) continue;
                    if (u->type == "edge") { edges.insert(id); continue; }
                    for (const ShaderLink& l : g.links) if (l.to == id) todo.push_back(l.from);
                }
                for (int id : edges)
                    for (const char* socket : {"Convex", "Concave"}) {
                        const std::string outer = output(*findShaderNode(g, id), socket), name = h.prefix + "edge" + std::to_string(id) + socket;
                        if (outer.empty()) continue;
                        h.outs[std::to_string(id) + ":" + socket] = name;
                        extraParams += ", float " + name;
                        extraArgs += ", " + outer;
                    }
            }
            const std::string hv = h.input(n, "Height", Fk);
            sh.helpers += "float " + fn + "(vec3 P, vec3 N, vec3 V, vec2 UV" + extraParams + ") {\n    Bsdf b0;\n" + h.body.str() + "    return " + hv + ";\n}\n";
            const std::string T = var(n, 6), B = var(n, 7), h0 = var(n, 5);
            body << "    vec3 " << T << ", " << B << "; basis(" << normal << ", " << T << ", " << B << ");\n";
            body << "    float " << h0 << " = " << fn << "(P, N, V, UV" << extraArgs << ");\n";
            declare(n, 0, "normalize(" + normal + " - (" + T + " * (" + fn + "(P + " + T + " * bumpEps, N, V, UV" + extraArgs + ") - " + h0 + ") + " + B + " * (" + fn +
                              "(P + " + B + " * bumpEps, N, V, UV" + extraArgs + ") - " + h0 + ")) / bumpEps * " + in("Distance", Fk) + " * clamp(" + in("Strength", Fk) + ", 0.0, 1.0))");
        } else if (t == "vectormath") {
            const std::string a = var(n, 8), b = var(n, 9);
            const std::string ea = in("A", Vk), eb = in("B", Vk), es = in("Scale", Fk);
            body << "    vec3 " << a << " = " << ea << ", " << b << " = " << eb << ";\n";
            static const char* vecOps[] = {"A + B", "A - B", "A * B", "vec3(safeDiv(A.x, B.x), safeDiv(A.y, B.y), safeDiv(A.z, B.z))", "A * S", "cross(A, B)",
                                           "(length(A) > 0.0 ? normalize(A) : vec3(0.0))", "", "", ""};
            static const char* valOps[] = {"", "", "", "", "", "", "", "length(A)", "dot(A, B)", "distance(A, B)"};
            const int k = std::clamp(op, 0, 9);
            auto sub = [&](std::string e) {
                std::string out;
                for (char c : e) out += c == 'A' ? a : c == 'B' ? b : c == 'S' ? "(" + es + ")" : std::string(1, c);
                return out;
            };
            declare(n, 0, *vecOps[k] ? sub(vecOps[k]) : "vec3(0.0)");
            declare(n, 1, *valOps[k] ? sub(valOps[k]) : "0.0");
        } else if (t == "math") {
            const std::string a = var(n, 8), b = var(n, 9);
            const std::string ea = in("A", Fk), eb = in("B", Fk);
            body << "    float " << a << " = " << ea << ", " << b << " = " << eb << ";\n";
            static const char* ops[] = {"A + B", "A - B", "A * B", "safeDiv(A, B)", "safePow(A, B)", "min(A, B)", "max(A, B)", "(A < B ? 1.0 : 0.0)", "(A > B ? 1.0 : 0.0)",
                                        "safeMod(A, B)", "abs(A)", "floor(A)", "fract(A)", "sin(A)", "cos(A)", "sqrt(max(A, 0.0))"};
            std::string out;
            for (char c : std::string(ops[std::clamp(op, 0, 15)])) out += c == 'A' ? a : c == 'B' ? b : std::string(1, c);
            declare(n, 0, out);
        } else if (t == "maprange") {
            const std::string fl = var(n, 6), fh = var(n, 7), tl = var(n, 8), th = var(n, 9);
            const std::string efl = in("From Min", Fk), efh = in("From Max", Fk), etl = in("To Min", Fk), eth = in("To Max", Fk), value = in("Value", Fk);
            body << "    float " << fl << " = " << efl << ", " << fh << " = " << efh << ", " << tl << " = " << etl << ", " << th << " = " << eth << ";\n";
            std::string r = "mix(" + tl + ", " + th + ", (" + value + " - " + fl + ") / (" + fh + " != " + fl + " ? " + fh + " - " + fl + " : 1e-9))";
            if (op == 0) r = "clamp(" + r + ", min(" + tl + ", " + th + "), max(" + tl + ", " + th + "))";
            declare(n, 0, r);
        } else if (t == "separatexyz" || t == "separatergb") {
            const std::string v = var(n, 9);
            const bool color = t == "separatergb";
            const std::string given = in(color ? "Color" : "Vector", color ? Ck : Vk);
            body << "    vec3 " << v << " = " << given << ";\n";
            declare(n, 0, v + ".x"); declare(n, 1, v + ".y"); declare(n, 2, v + ".z");
        } else if (t == "combinexyz") declare(n, 0, "vec3(" + in("X", Fk) + ", " + in("Y", Fk) + ", " + in("Z", Fk) + ")");
        else if (t == "combinergb") declare(n, 0, "vec3(" + in("R", Fk) + ", " + in("G", Fk) + ", " + in("B", Fk) + ")");
        else if (t == "objectinfo") declare(n, 0, "nodePiece.x");
        else if (t == "knots" || t == "scratches") {
            const std::string vec = in("Vector", Vk), normal = in("Normal", Vk), amount = in("Amount", Fk);
            const bool knots = t == "knots";
            const std::string a = in(knots ? "Spacing" : "Length", Fk), b = in(knots ? "Size" : "Width", Fk);
            for (int k = 0; k < (int)d->outputs.size(); ++k) declare(n, k, d->outputs[k].kind == Vk ? "vec3(0.0)" : "0.0");
            body << "    " << (knots ? "woodKnots(" : "scratchLines(") << vec << ", normalize(" << normal << "), " << a << ", " << b << ", " << amount;
            if (knots) body << ", " << std::clamp(op, 0, 3);
            for (int k = 0; k < (int)d->outputs.size(); ++k) body << ", " << var(n, k);
            body << ");\n";
        }
    }
};
} // namespace

ShaderCode shaderCode(const Part& part, const std::vector<const ShaderGraph*>& graphs, bool previews) {
    ShaderCode out;
    Shared sh{part, out.params, {}, out.errors, {}, &out.images};
    std::string functions;
    for (int gi = 0; gi < (int)graphs.size(); ++gi) {
        const ShaderGraph& g = *graphs[gi];
        Gen gen{sh, g, gi, ""};
        std::string result;
        const ShaderNode* shown = previews && g.previewNode ? findShaderNode(g, g.previewNode) : nullptr;
        const NodeDef* shownDef = shown ? shaderNodeDef(shown->type) : nullptr;
        const SocketDef* shownSocket = shownDef ? shaderSocket(*shownDef, g.previewSocket.c_str(), true) : nullptr;
        if (shownSocket) {
            // The preview: a shader as it is, any other value as a flat glow of that color, as Blender's viewer.
            const std::string v = gen.output(*shown, shownSocket->name);
            if (!v.empty() && shownSocket->kind == SocketKind::Shader) result = v;
            else if (!v.empty()) {
                const std::string pv = "preview" + std::to_string(gi);
                gen.body << "    Bsdf " << pv << " = b0;\n    " << pv << ".base = vec3(0.0); " << pv << ".metal = 0.0; " << pv << ".spec = 0.0; " << pv << ".trans = 0.0; "
                         << pv << ".emit = max(" << Gen::convert(v, shownSocket->kind, SocketKind::Color) << ", vec3(0.0));\n";
                result = pv;
            }
        } else
            for (const ShaderNode& n : g.nodes)
                if (n.type == "output") { if (shaderLinkInto(g, n.id, "Surface")) result = gen.input(n, "Surface", SocketKind::Shader); break; }
        functions += "void nodes" + std::to_string(gi) + "(vec3 P, vec3 N, vec3 V, vec2 UV, inout Bsdf b) {\n    Bsdf b0 = b;\n" + gen.body.str();
        if (!result.empty()) functions += "    b = " + result + ";\n";
        functions += "}\n";
    }
    std::string dispatch = "void nodeMaterial(int g, vec3 P, vec3 N, vec3 V, vec2 UV, inout Bsdf b) {\n";
    for (int gi = 0; gi < (int)graphs.size(); ++gi)
        dispatch += std::string(gi ? "    else " : "    ") + "if (g == " + std::to_string(gi) + ") nodes" + std::to_string(gi) + "(P, N, V, UV, b);\n";
    dispatch += "}\n";
    out.glsl = std::string(kNodePrelude) + kNodePrelude2 + sh.helpers + functions + dispatch;
    if (out.params.empty()) out.params.push_back(0);
    return out;
}

ShaderGraph shaderShowcaseGraph() {
    ShaderGraph g;
    auto node = [&](const char* type, float col, float row) { return addShaderNode(g, type, col * 240.0f, row * 290.0f); };
    auto set = [&](int id, const char* input, float a, float b, float c) { findShaderNode(g, id)->values[input] = {a, b, c}; };
    auto one = [&](int id, const char* input, float v) { set(id, input, v, v, v); };
    auto link = [&](int a, const char* out, int b, const char* in) { linkShaderNodes(g, a, out, b, in, nullptr); };
    const int coord = node("texcoord", 0, 0), mapping = node("mapping", 1, 0), noise = node("noise", 2, 0), ramp = node("ramp", 3, 0);
    const int rgb = node("rgb", 1, 1), checker = node("checker", 2, 1), mixc = node("mixcolor", 4, 0);
    const int voronoi = node("voronoi", 2, 2), bump = node("bump", 4, 2);
    const int wave = node("wave", 2, 3), layer = node("layerweight", 1, 3), math = node("math", 3, 3), range = node("maprange", 4, 3);
    const int gradient = node("gradient", 0, 4), invert = node("invert", 1, 4), bc = node("brightcontrast", 2, 4), seprgb = node("separatergb", 3, 4);
    const int cxyz = node("combinexyz", 4, 4), vmath = node("vectormath", 5, 4), sxyz = node("separatexyz", 6, 4), crgb = node("combinergb", 7, 4);
    const int value = node("value", 6, 3), emission = node("emission", 8, 3), image = node("image", 4, 5);
    const int fresnel = node("fresnel", 6, 2), fac = node("math", 7, 2);
    const int bsdf = node("principled", 6, 0), mixs = node("mixshader", 9, 1), out = node("output", 10, 1);
    link(coord, "Object", mapping, "Vector");
    set(mapping, "Scale", 0.01f, 0.01f, 0.01f); // parts are in millimeters: features of a few centimeters
    link(mapping, "Vector", noise, "Vector");
    one(noise, "Detail", 4);
    link(noise, "Fac", ramp, "Fac");
    findShaderNode(g, ramp)->stops = {{0.4f, 0.02f, 0.03f, 0.05f}, {0.6f, 0.6f, 0.25f, 0.08f}};
    set(rgb, "Color", 0.05f, 0.2f, 0.6f);
    link(rgb, "Color", checker, "Color1");
    one(checker, "Scale", 0.05f);
    link(ramp, "Color", mixc, "A");
    link(checker, "Color", mixc, "B");
    findShaderNode(g, mixc)->option = 1; // Multiply
    one(mixc, "Fac", 0.3f);
    link(mixc, "Color", bsdf, "Base Color");
    one(voronoi, "Scale", 0.15f);
    link(voronoi, "Distance", bump, "Height");
    one(bump, "Strength", 0.6f);
    link(bump, "Normal", bsdf, "Normal");
    one(wave, "Scale", 0.02f);
    link(wave, "Fac", math, "A");
    findShaderNode(g, math)->option = 2; // Multiply
    link(layer, "Facing", math, "B");
    link(math, "Value", range, "Value");
    one(range, "To Min", 0.15f);
    one(range, "To Max", 0.6f);
    link(range, "Result", bsdf, "Roughness");
    link(coord, "Object", gradient, "Vector");
    link(gradient, "Color", invert, "Color");
    link(invert, "Color", bc, "Color");
    link(bc, "Color", seprgb, "Color");
    link(seprgb, "R", cxyz, "X");
    link(seprgb, "G", cxyz, "Y");
    link(seprgb, "B", cxyz, "Z");
    link(cxyz, "Vector", vmath, "A");
    findShaderNode(g, vmath)->option = 4; // Scale
    link(vmath, "Vector", sxyz, "Vector");
    link(image, "Alpha", vmath, "Scale"); // no file: alpha 1, the scale it had
    link(sxyz, "X", crgb, "R");
    one(crgb, "G", 0.4f);
    const int edge = node("edge", 6, 5);
    link(edge, "Convex", crgb, "B");
    const int streaks = node("streaks", 5, 5);
    link(streaks, "Streaks", wave, "Distortion");
    const int knots = node("knots", 6, 6), scratches = node("scratches", 7, 6), info = node("objectinfo", 5, 6);
    link(knots, "Vector", voronoi, "Vector");
    link(scratches, "Fac", streaks, "Source");
    link(info, "Random", fresnel, "IOR");
    link(crgb, "Color", emission, "Color");
    one(value, "Value", 2);
    link(value, "Value", emission, "Strength");
    link(fresnel, "Fac", fac, "A");
    findShaderNode(g, fac)->option = 2; // Multiply
    one(fac, "B", 0.2f);
    link(fac, "Value", mixs, "Fac");
    link(bsdf, "BSDF", mixs, "Shader A");
    const int glass = node("glass", 8, 4), glow = node("mixshader", 9, 3);
    link(emission, "Emission", glow, "Shader A");
    link(glass, "BSDF", glow, "Shader B");
    one(glow, "Fac", 0.3f);
    link(glow, "Shader", mixs, "Shader B");
    link(mixs, "Shader", out, "Surface");
    return g;
}

ShaderGraph shaderWornPaintGraph() {
    ShaderGraph g;
    auto node = [&](const char* type, float col, float row) { return addShaderNode(g, type, col * 240.0f, row * 290.0f); };
    auto set = [&](int id, const char* input, float a, float b, float c) { findShaderNode(g, id)->values[input] = {a, b, c}; };
    auto one = [&](int id, const char* input, float v) { set(id, input, v, v, v); };
    auto link = [&](int a, const char* out, int b, const char* in) { linkShaderNodes(g, a, out, b, in, nullptr); };
    const int coord = node("texcoord", 0, 1), edge = node("edge", 1, 0), chips = node("noise", 1, 1), blotch = node("noise", 1, 2), grime = node("noise", 1, 3);
    const int add = node("math", 2, 0), wear = node("maprange", 3, 0), crevice = node("maprange", 2, 1), spots = node("maprange", 2, 2), rust = node("math", 3, 1);
    const int rustColor = node("ramp", 3, 2), grimeRamp = node("ramp", 3, 3), height = node("math", 4, 3), metal = node("math", 4, 1);
    const int bare = node("mixcolor", 4, 0), rusted = node("mixcolor", 5, 0), dirty = node("mixcolor", 6, 0);
    const int roughWear = node("mixcolor", 4, 2), roughRust = node("mixcolor", 5, 2), bump = node("bump", 5, 3);
    const int bsdf = node("principled", 7, 0), out = node("output", 8, 0);
    // Chips: where an outside edge is near and the chip noise is high, so the paint breaks off in flakes, not a band.
    one(edge, "Radius", 10);
    link(coord, "Object", chips, "Vector");
    one(chips, "Scale", 0.12f); one(chips, "Detail", 6); one(chips, "Roughness", 0.65f);
    link(edge, "Convex", add, "A");
    link(chips, "Fac", add, "B");
    link(add, "Value", wear, "Value");
    one(wear, "From Min", 0.66f); one(wear, "From Max", 0.76f);
    // Rust: blotches anywhere, and inside corners where water would sit.
    link(coord, "Object", blotch, "Vector");
    one(blotch, "Scale", 0.01f); one(blotch, "Detail", 6); one(blotch, "Roughness", 0.6f);
    link(blotch, "Fac", spots, "Value");
    one(spots, "From Min", 0.58f); one(spots, "From Max", 0.7f);
    link(edge, "Concave", crevice, "Value");
    one(crevice, "From Min", 0.2f); one(crevice, "From Max", 0.7f);
    link(spots, "Result", rust, "A");
    link(crevice, "Result", rust, "B");
    findShaderNode(g, rust)->option = 6; // Maximum
    link(coord, "Object", grime, "Vector");
    one(grime, "Scale", 0.06f); one(grime, "Detail", 3);
    link(grime, "Fac", rustColor, "Fac");
    findShaderNode(g, rustColor)->stops = {{0.3f, 0.1f, 0.03f, 0.01f}, {0.7f, 0.3f, 0.1f, 0.025f}};
    link(grime, "Fac", grimeRamp, "Fac");
    findShaderNode(g, grimeRamp)->stops = {{0.35f, 0.45f, 0.42f, 0.38f}, {0.75f, 1, 1, 1}};
    // Color: faded green paint, bare steel where chipped, rust over both, grime over all.
    link(wear, "Result", bare, "Fac");
    set(bare, "A", 0.087f, 0.148f, 0.106f);
    set(bare, "B", 0.62f, 0.62f, 0.64f);
    link(bare, "Color", rusted, "A");
    link(rust, "Value", rusted, "Fac");
    link(rustColor, "Color", rusted, "B");
    link(rusted, "Color", dirty, "A");
    link(grimeRamp, "Color", dirty, "B");
    findShaderNode(g, dirty)->option = 1; // Multiply
    one(dirty, "Fac", 1);
    link(dirty, "Color", bsdf, "Base Color");
    // Metal only where bare and not rusted; paint semi-gloss, steel shiny, rust dull.
    link(wear, "Result", metal, "A");
    link(rust, "Value", metal, "B");
    findShaderNode(g, metal)->option = 1; // Subtract
    link(metal, "Value", bsdf, "Metallic");
    link(wear, "Result", roughWear, "Fac");
    one(roughWear, "A", 0.5f); one(roughWear, "B", 0.22f);
    link(roughWear, "Color", roughRust, "A");
    link(rust, "Value", roughRust, "Fac");
    one(roughRust, "B", 0.9f);
    link(roughRust, "Color", bsdf, "Roughness");
    // The paint's thickness: chips sunk, rust swollen.
    link(rust, "Value", height, "A");
    link(wear, "Result", height, "B");
    findShaderNode(g, height)->option = 1; // Subtract
    // Round each chip the paint lifts into a lip before it drops; the chips sink by twice as much, so they stay below it.
    const int lip = node("maprange", 5, 4), lifted = node("math", 6, 4), deeper = node("math", 5, 5);
    link(add, "Value", lip, "Value");
    one(lip, "From Min", 0.58f); one(lip, "From Max", 0.66f); one(lip, "To Max", 0.8f);
    link(height, "Value", lifted, "A");
    link(lip, "Result", lifted, "B"); // Add
    link(lifted, "Value", deeper, "A");
    link(wear, "Result", deeper, "B");
    findShaderNode(g, deeper)->option = 1; // Subtract
    link(deeper, "Value", bump, "Height");
    one(bump, "Distance", 0.6f);
    link(bump, "Normal", bsdf, "Normal");
    link(bsdf, "BSDF", out, "Surface");
    frameShaderParts(g, {{"Where", "The part's position and its edges.", {coord, edge}},
                         {"Chipped paint", "Paint broken off in flakes on outside edges.", {chips, add, wear}},
                         {"Rust", "Blotches anywhere, and inside corners where water sits.", {blotch, spots, crevice, rust, rustColor}},
                         {"Color", "Paint, bare steel where chipped, rust over both, grime over all.\nMix's A is the paint.", {grime, grimeRamp, bare, rusted, dirty}},
                         {"Shine", "Metal only where bare and not rusted; rust is dull.", {metal, roughWear, roughRust}},
                         {"Relief", "Chips sunk, the paint lifted round them, rust swollen.", {height, lip, lifted, deeper, bump}}});
    return g;
}

ShaderGraph shaderGalvanizedGraph() {
    ShaderGraph g;
    auto node = [&](const char* type, float col, float row) { return addShaderNode(g, type, col * 240.0f, row * 330.0f); };
    auto set = [&](int id, const char* input, float a, float b, float c) { findShaderNode(g, id)->values[input] = {a, b, c}; };
    auto one = [&](int id, const char* input, float v) { set(id, input, v, v, v); };
    auto link = [&](int a, const char* out, int b, const char* in) { linkShaderNodes(g, a, out, b, in, nullptr); };
    auto op = [&](int id, int option) { findShaderNode(g, id)->option = option; };
    const int coord = node("texcoord", 0, 1), warpNoise = node("noise", 1, 0), warpScale = node("vectormath", 2, 0), warped = node("vectormath", 3, 0);
    const int cells = node("voronoi", 4, 0), parts = node("separatergb", 5, 0), tone = node("ramp", 6, 0), rough = node("maprange", 6, 1);
    const int tiltDir = node("vectormath", 5, 2), tiltScale = node("vectormath", 6, 2), tilted = node("vectormath", 7, 2);
    const int edges = node("voronoi", 4, 3), rim = node("maprange", 5, 3), plate = node("math", 6, 3), thickness = node("math", 6, 4);
    const int fine = node("noise", 7, 4), relief = node("math", 7, 3), bump = node("bump", 8, 2), raised = node("maprange", 5, 4);
    const int mottleRamp = node("ramp", 7, 1), mottle = node("mixcolor", 8, 1);
    const int sizeNoise = node("noise", 1, -1), sizeScale = node("vectormath", 2, -1), warped2 = node("vectormath", 3, -1);
    const int bsdf = node("principled", 9, 0), out = node("output", 10, 0);
    // Spangles: zinc crystals of about 7 mm, not Voronoi's even tiling. A slow, strong warp stretches the cells in some
    // places and squeezes them in others, so big plates sit beside small islands; a finer one makes their outlines lumpy.
    link(coord, "Object", warpNoise, "Vector");
    one(warpNoise, "Scale", 0.3f); one(warpNoise, "Detail", 3); one(warpNoise, "Roughness", 0.55f);
    link(warpNoise, "Color", warpScale, "A");
    op(warpScale, 4); // Scale
    one(warpScale, "Scale", 4.5f);
    link(warpScale, "Vector", warped, "A");
    link(coord, "Object", warped, "B");
    op(warped, 0); // Add
    link(coord, "Object", sizeNoise, "Vector");
    one(sizeNoise, "Scale", 0.025f); one(sizeNoise, "Detail", 1);
    link(sizeNoise, "Color", sizeScale, "A");
    op(sizeScale, 4); // Scale
    one(sizeScale, "Scale", 7);
    link(warped, "Vector", warped2, "A");
    link(sizeScale, "Vector", warped2, "B");
    op(warped2, 0); // Add
    link(warped2, "Vector", cells, "Vector");
    one(cells, "Scale", 0.14f);
    // Each spangle its own shade and gloss, from its random color: dark, mid and bright levels with soft blends between,
    // as real spangles are crystals that mostly catch the light or don't, mottled softly by the crinkle's noise.
    link(cells, "Color", parts, "Color");
    link(parts, "R", tone, "Fac");
    findShaderNode(g, tone)->stops = {{0.22f, 0.47f, 0.49f, 0.53f}, {0.38f, 0.63f, 0.65f, 0.69f},
                                      {0.6f, 0.66f, 0.68f, 0.71f}, {0.76f, 0.87f, 0.88f, 0.9f}};
    link(tone, "Color", mottle, "A");
    link(fine, "Fac", mottleRamp, "Fac");
    findShaderNode(g, mottleRamp)->stops = {{0.3f, 0.82f, 0.82f, 0.82f}, {0.7f, 1, 1, 1}};
    link(mottleRamp, "Color", mottle, "B");
    op(mottle, 1); // Multiply
    one(mottle, "Fac", 1);
    link(mottle, "Color", bsdf, "Base Color");
    link(parts, "G", rough, "Value");
    one(rough, "To Min", 0.12f); one(rough, "To Max", 0.4f);
    link(rough, "Result", bsdf, "Roughness");
    one(bsdf, "Metallic", 1);
    // Each spangle a facet tilted its own way: the normal plus a small random vector per cell, given to Bump as its
    // Normal. Not a sloped height through Bump: its step at the cells' borders became a steep slope, black slits.
    // Bump adds the relief: each spangle a plate of its own thickness (its random color's blue), beveled down to the
    // border over 0.04 of a cell (Voronoi's Distance to Edge through Map Range), so the thicker plates show a lit rim. A
    // bare step between cells would be invisible: Bump compares heights a thousandth of a millimetre apart. The fine
    // crinkle of the zinc goes over all.
    link(cells, "Color", tiltDir, "A");
    set(tiltDir, "B", 0.5f, 0.5f, 0.5f);
    op(tiltDir, 1); // Subtract
    link(tiltDir, "Vector", tiltScale, "A");
    op(tiltScale, 4); // Scale
    one(tiltScale, "Scale", 0.2f);
    link(coord, "Normal", tilted, "A");
    link(tiltScale, "Vector", tilted, "B");
    op(tilted, 0); // Add
    link(tilted, "Vector", bump, "Normal");
    link(coord, "Object", fine, "Vector");
    one(fine, "Scale", 0.7f); one(fine, "Detail", 4); one(fine, "Roughness", 0.55f);
    link(warped2, "Vector", edges, "Vector");
    one(edges, "Scale", 0.14f); // the spangles' own cells: keep it equal to theirs
    op(edges, 1); // Distance to Edge
    link(edges, "Distance", rim, "Value");
    one(rim, "From Min", 0); one(rim, "From Max", 0.06f);
    link(rim, "Result", plate, "A");
    // Only a few flakes stand proud (about one in ten): the rest stay flat, so most borders show no rim at all.
    link(parts, "B", raised, "Value");
    one(raised, "From Min", 0.85f); one(raised, "From Max", 0.95f);
    link(raised, "Result", plate, "B");
    op(plate, 2); // Multiply
    link(plate, "Value", thickness, "A");
    one(thickness, "B", 0.5f); // the plates' thickness against the crinkle's
    op(thickness, 2); // Multiply
    link(thickness, "Value", relief, "A");
    link(fine, "Fac", relief, "B");
    op(relief, 0); // Add
    link(relief, "Value", bump, "Height");
    one(bump, "Distance", 0.2f);
    link(bump, "Normal", bsdf, "Normal");
    link(bsdf, "BSDF", out, "Surface");
    frameShaderParts(g, {{"Bent coordinates", "Two noises push the position about, so the spangles come in uneven sizes with lumpy outlines.", {coord, warpNoise, warpScale, warped, sizeNoise, sizeScale, warped2}},
                         {"Spangles", "Each zinc crystal, with a random color of its own.\nBoth Voronois keep the same Scale.", {cells, parts, edges}},
                         {"Crinkle", "The zinc's fine skin.", {fine}},
                         {"Shade and gloss", "Each spangle dark, mid or bright, and more or less shiny.", {tone, mottleRamp, mottle, rough}},
                         {"Tilt", "Each spangle a facet turned its own way.", {tiltDir, tiltScale, tilted}},
                         {"Relief", "A few spangles stand proud, with a beveled rim.", {rim, raised, plate, thickness, relief, bump}}});
    return g;
}

ShaderGraph shaderConcreteGraph() {
    ShaderGraph g;
    auto node = [&](const char* type, float col, float row) { return addShaderNode(g, type, col * 240.0f, row * 330.0f); };
    auto set = [&](int id, const char* input, float a, float b, float c) { findShaderNode(g, id)->values[input] = {a, b, c}; };
    auto one = [&](int id, const char* input, float v) { set(id, input, v, v, v); };
    auto link = [&](int a, const char* out, int b, const char* in) { linkShaderNodes(g, a, out, b, in, nullptr); };
    auto op = [&](int id, int option) { findShaderNode(g, id)->option = option; };
    const int Subtract = 1, Multiply = 2, Maximum = 6; // Math's options
    // One value sizes everything: 1 is a real wall in mm, smaller for a small prop.
    const int size = node("value", 0, 0), inverse = node("math", 1, 0), coord = node("texcoord", 0, 1), at = node("vectormath", 2, 0);
    one(size, "Value", 1);
    link(size, "Value", inverse, "B");
    one(inverse, "A", 1);
    op(inverse, 3); // Divide
    link(coord, "Object", at, "A");
    link(inverse, "Value", at, "Scale");
    op(at, 4); // Scale
    auto sized = [&](float col, float row, float v) { const int m = node("math", col, row); op(m, 2); one(m, "A", v); link(size, "Value", m, "B"); return m; };
    // The cast surface: wide soft clouds of lighter and darker cement, and a fine sandy grain.
    const int clouds = node("noise", 3, 0), tone = node("ramp", 4, 0), grain = node("noise", 3, 1), grainTone = node("ramp", 4, 1), cast = node("mixcolor", 5, 0);
    link(at, "Vector", clouds, "Vector");
    one(clouds, "Scale", 0.005f); one(clouds, "Detail", 6); one(clouds, "Roughness", 0.6f); one(clouds, "Distortion", 0.4f);
    link(clouds, "Fac", tone, "Fac");
    findShaderNode(g, tone)->stops = {{0.3f, 0.25f, 0.237f, 0.21f}, {0.5f, 0.345f, 0.33f, 0.295f}, {0.7f, 0.43f, 0.415f, 0.38f}};
    link(at, "Vector", grain, "Vector");
    one(grain, "Scale", 0); one(grain, "Detail", 4); one(grain, "Roughness", 0.65f);
    link(grain, "Fac", grainTone, "Fac");
    findShaderNode(g, grainTone)->stops = {{0.3f, 0.78f, 0.78f, 0.78f}, {0.65f, 1, 1, 1}};
    link(tone, "Color", cast, "A");
    link(grainTone, "Color", cast, "B");
    op(cast, 1); // Multiply
    one(cast, "Fac", 1);
    // Air pockets: round pores, each cell's random color giving its size; under half the cells have one.
    const int pores = node("voronoi", 3, 2), poreRandom = node("separatergb", 4, 2), poreSize = node("maprange", 5, 2), poreIn = node("math", 6, 2), pore = node("maprange", 7, 2);
    // Their outlines are pushed about by a noise of their own size: the Value node is how far, in mm (0: round). The
    // noise is centered first, so changing it deforms the pores where they are.
    const int deform = node("value", 0, 2), poreNoise = node("noise", 0, 3), centered = node("vectormath", 1, 3), push = node("vectormath", 1, 2), bent = node("vectormath", 2, 2);
    one(deform, "Value", 9);
    link(at, "Vector", poreNoise, "Vector");
    one(poreNoise, "Scale", 0.15f); one(poreNoise, "Detail", 1.8f); one(poreNoise, "Roughness", 0.46f);
    link(poreNoise, "Color", centered, "A");
    set(centered, "B", 0.5f, 0.5f, 0.5f);
    op(centered, 1); // Subtract
    link(centered, "Vector", push, "A");
    link(deform, "Value", push, "Scale");
    op(push, 4); // Scale
    link(push, "Vector", bent, "A");
    link(at, "Vector", bent, "B");
    op(bent, 0); // Add
    link(bent, "Vector", pores, "Vector");
    one(pores, "Scale", 0.05f);
    link(pores, "Color", poreRandom, "Color");
    link(poreRandom, "R", poreSize, "Value");
    one(poreSize, "From Min", 0.4f); one(poreSize, "To Min", -0.1f); one(poreSize, "To Max", 0.22f);
    link(poreSize, "Result", poreIn, "A");
    link(pores, "Distance", poreIn, "B");
    op(poreIn, Subtract);
    link(poreIn, "Value", pore, "Value");
    one(pore, "From Max", 0.05f);
    // Spalls: a few larger patches where the skin broke off, ragged because their coordinates are shaken by a noise.
    const int shake = node("noise", 2, 4), shaken = node("vectormath", 3, 4), ragged = node("vectormath", 4, 4);
    const int spalls = node("voronoi", 5, 4), spallRandom = node("separatergb", 6, 4), spallSize = node("maprange", 7, 4), spallIn = node("math", 8, 4), spall = node("maprange", 9, 4);
    link(at, "Vector", shake, "Vector");
    one(shake, "Scale", 0.06f); one(shake, "Detail", 3); one(shake, "Roughness", 0.65f);
    link(shake, "Color", shaken, "A");
    op(shaken, 4); // Scale
    one(shaken, "Scale", 45);
    link(shaken, "Vector", ragged, "A");
    link(at, "Vector", ragged, "B");
    op(ragged, 0); // Add
    link(ragged, "Vector", spalls, "Vector");
    one(spalls, "Scale", 0.009f);
    link(spalls, "Color", spallRandom, "Color");
    link(spallRandom, "G", spallSize, "Value");
    one(spallSize, "From Min", 0.6f); one(spallSize, "To Min", -0.1f); one(spallSize, "To Max", 0.24f);
    link(spallSize, "Result", spallIn, "A");
    link(spalls, "Distance", spallIn, "B");
    op(spallIn, Subtract);
    link(spallIn, "Value", spall, "Value");
    one(spall, "From Max", 0.02f);
    // Hairline cracks: the borders of very large cells, shown only where a wide noise is high, so they start and stop.
    const int crackCells = node("voronoi", 5, 5), crackLine = node("maprange", 6, 5), crackWhere = node("noise", 5, 6), crackPart = node("maprange", 6, 6), crack = node("math", 7, 5);
    link(ragged, "Vector", crackCells, "Vector");
    one(crackCells, "Scale", 0.0022f);
    op(crackCells, 1); // Distance to Edge
    link(crackCells, "Distance", crackLine, "Value");
    one(crackLine, "From Max", 0.0035f); one(crackLine, "To Min", 1); one(crackLine, "To Max", 0);
    link(at, "Vector", crackWhere, "Vector");
    one(crackWhere, "Scale", 0.003f); one(crackWhere, "Detail", 0); one(crackWhere, "Roughness", 0);
    link(crackWhere, "Fac", crackPart, "Value");
    one(crackPart, "From Min", 0.5f); one(crackPart, "From Max", 0.6f);
    link(crackLine, "Result", crack, "A");
    link(crackPart, "Result", crack, "B");
    op(crack, Multiply);
    // Broken corners and the dirt in inside ones, then the water: Edge Wear and Water Streaks, both from the real shape.
    const int radius = sized(2, 7, 9), edge = node("edge", 3, 7), chipAdd = node("math", 5, 7), chip = node("maprange", 6, 7);
    link(radius, "Value", edge, "Radius");
    link(edge, "Convex", chipAdd, "A");
    link(shake, "Fac", chipAdd, "B");
    op(chipAdd, 0); // Add
    link(chipAdd, "Value", chip, "Value");
    one(chip, "From Min", 0.95f); one(chip, "From Max", 1.1f);
    const int length = sized(2, 8, 1600), width = sized(2, 9, 70), streaks = node("streaks", 3, 8);
    link(length, "Value", streaks, "Length");
    link(width, "Value", streaks, "Width");
    one(streaks, "Amount", 0.52f); one(streaks, "Edge Angle", 255.95f); one(streaks, "Leaks", 0);
    // Color: spalls and chips show the rougher, sandier inside; water stains; pores and cracks are dark holes over all.
    const int broken = node("math", 10, 3), holes = node("math", 8, 2), inside = node("mixcolor", 8, 0), stained = node("mixcolor", 9, 0), dirty = node("mixcolor", 10, 0), dark = node("mixcolor", 11, 0);
    link(spall, "Result", broken, "A");
    link(chip, "Result", broken, "B");
    op(broken, Maximum);
    link(pore, "Result", holes, "A");
    link(crack, "Value", holes, "B");
    op(holes, Maximum);
    link(broken, "Value", inside, "Fac");
    link(cast, "Color", inside, "A");
    const int rubble = node("ramp", 7, 1); // the inside: pale sand and stones, dark between them
    link(shake, "Fac", rubble, "Fac");
    findShaderNode(g, rubble)->stops = {{0.38f, 0.22f, 0.21f, 0.2f}, {0.5f, 0.7f, 0.69f, 0.67f}, {0.62f, 1.05f, 1.02f, 0.98f}};
    link(rubble, "Color", inside, "B");
    op(inside, 1); // Multiply
    link(inside, "Color", stained, "A");
    set(stained, "B", 0.13f, 0.13f, 0.115f);
    op(stained, 1); // Multiply
    link(streaks, "Streaks", stained, "Fac");
    link(stained, "Color", dirty, "A");
    set(dirty, "B", 0.45f, 0.43f, 0.38f);
    op(dirty, 1); // Multiply
    link(edge, "Concave", dirty, "Fac");
    link(dirty, "Color", dark, "A");
    set(dark, "B", 0.16f, 0.15f, 0.14f);
    op(dark, 1); // Multiply
    link(holes, "Value", dark, "Fac");
    // Dry concrete has a slight sheen; stained, it is fully matte.
    const int rough = node("maprange", 11, 2);
    link(streaks, "Streaks", rough, "Value");
    one(rough, "From Max", 3.6f); one(rough, "To Min", 0.63f); one(rough, "To Max", 5.48f);
    // Relief: pores and cracks sunk, broken patches sunk and lumpy, the grain over all.
    const int depthSize = sized(2, 10, 1.2f), lumps = node("math", 11, 4), brokenDepth = node("math", 11, 3), grainDepth = node("math", 8, 3), top = node("math", 12, 4), relief = node("math", 13, 4), bump = node("bump", 13, 2);
    link(shake, "Fac", lumps, "A");
    one(lumps, "B", 5);
    op(lumps, Multiply);
    link(broken, "Value", brokenDepth, "A");
    link(lumps, "Value", brokenDepth, "B");
    op(brokenDepth, Multiply);
    link(grain, "Fac", grainDepth, "A");
    one(grainDepth, "B", 0.35f);
    op(grainDepth, Multiply);
    link(grainDepth, "Value", top, "A");
    link(brokenDepth, "Value", top, "B");
    op(top, Subtract);
    link(top, "Value", relief, "A");
    link(holes, "Value", relief, "B");
    op(relief, Subtract);
    link(relief, "Value", bump, "Height");
    link(depthSize, "Value", bump, "Distance");
    const int bsdf = node("principled", 14, 0), out = node("output", 15, 0);
    one(bsdf, "Specular", 0.5f);
    link(dark, "Color", bsdf, "Base Color");
    link(rough, "Result", bsdf, "Roughness");
    link(bump, "Normal", bsdf, "Normal");
    link(bsdf, "BSDF", out, "Surface");
    frameShaderParts(g, {{"Size", "Scales everything. 1 is a real wall, in mm.", {size, inverse, coord, at}},
                         {"Cast surface", "Wide soft clouds of cement, and a fine sandy grain.", {clouds, tone, grain, grainTone, cast}},
                         {"Air pockets", "Round pores of many sizes. The Value is how far their outlines are deformed, in mm (0: round).", {deform, poreNoise, centered, push, bent, pores, poreRandom, poreSize, poreIn, pore}},
                         {"Broken patches", "Ragged places where the skin came off.", {shake, shaken, ragged, spalls, spallRandom, spallSize, spallIn, spall}},
                         {"Hairline cracks", "Borders of very large cells, shown only here and there.", {crackCells, crackLine, crackWhere, crackPart, crack}},
                         {"Edges and water", "Chipped corners, and the stains water leaves under edges.", {radius, edge, chipAdd, chip, length, width, streaks}},
                         {"Color", "The rough inside where broken, water stains, dirt in corners, then pores and cracks dark over all.", {broken, holes, rubble, inside, stained, dirty, dark}},
                         {"Shine", "A slight sheen when dry, matte where stained.", {rough}},
                         {"Relief", "Pores, cracks and broken patches sunk; the grain over all.", {depthSize, lumps, brokenDepth, grainDepth, top, relief, bump}}});
    return g;
}

// --- Frames ---
const unsigned kShaderFrameColors[8] = {0x00A7C8, 0x36CA5C, 0xFFB44E, 0x9599FF, 0xFF8080, 0xC67CF8, 0xB0E100, 0xE1CAFD};
namespace { const float kFramePad = 30; }
namespace {
float rowsOf(const SocketDef& s) { return s.kind == SocketKind::Vector && s.editable ? 2.0f : 1.0f; } // x, y, z under its name
float rowsAbove(const ShaderNode& n, const NodeDef& d) { return 1 + (float)d.outputs.size() + (n.type == "image") + !d.options.empty() + (n.type == "ramp" ? 3 + (float)n.stops.size() : 0); } // the inputs
}
float shaderNodeWidth(const ShaderNode& n) { return isReroute(n.type) ? kRerouteSize : kShaderNodeWidth; }
float shaderNodeHeight(const ShaderNode& n) {
    if (isReroute(n.type)) return kRerouteSize;
    const NodeDef* d = shaderNodeDef(n.type);
    if (!d) return 2 * kShaderRow;
    float rows = rowsAbove(n, *d);
    for (const SocketDef& s : d->inputs) rows += rowsOf(s);
    return rows * kShaderRow + 12;
}
float shaderSocketY(const ShaderNode& n, const std::string& socket, bool output) {
    if (isReroute(n.type)) return n.y + kRerouteSize / 2;
    const NodeDef* d = shaderNodeDef(n.type);
    if (!d) return n.y;
    float rows = output ? 1 : rowsAbove(n, *d);
    for (const SocketDef& s : output ? d->outputs : d->inputs) {
        if (socket == s.name) break;
        rows += output ? 1 : rowsOf(s);
    }
    return n.y + (rows + 0.5f) * kShaderRow + 4;
}
float shaderFrameHead(const ShaderFrame& f) {
    if (f.text.empty()) return 44;
    const float letters = std::max(8.0f, (f.w - 24) / 7.5f); // a line's, about
    float lines = 0;
    for (size_t a = 0;;) {
        const size_t b = f.text.find('\n', a);
        lines += std::max(1.0f, std::ceil((float)((b == std::string::npos ? f.text.size() : b) - a) / letters));
        if (b == std::string::npos) break;
        a = b + 1;
    }
    return 48 + lines * 18;
}
void frameShaderParts(ShaderGraph& g, const std::vector<ShaderPart>& parts) {
    const float stepX = kShaderNodeWidth + 50, gapY = 24;
    std::map<int, int> partOf, column;
    for (size_t p = 0; p < parts.size(); ++p) for (int id : parts[p].nodes) partOf[id] = (int)p;
    // Each node's column in its own part: one past what feeds it there. Links make no loop, so this ends.
    std::function<int(int)> columnOf = [&](int id) {
        if (auto it = column.find(id); it != column.end()) return it->second;
        int c = 0;
        for (const ShaderLink& l : g.links) if (l.to == id && partOf.count(l.from) == partOf.count(id) && (!partOf.count(id) || partOf[l.from] == partOf[id])) c = std::max(c, columnOf(l.from) + 1);
        return column[id] = c;
    };
    // A frame's column: past the earlier frames that feed it.
    std::vector<int> deep(parts.size(), 0);
    for (size_t p = 0; p < parts.size(); ++p)
        for (const ShaderLink& l : g.links) if (partOf.count(l.from) && partOf.count(l.to) && partOf[l.to] == (int)p && partOf[l.from] < (int)p) deep[p] = std::max(deep[p], deep[partOf[l.from]] + 1);
    g.frames.clear();
    float left = 0;
    const int last = deep.empty() ? -1 : *std::max_element(deep.begin(), deep.end());
    for (int c = 0; c <= last; ++c) {
        float top = 0, widest = 0;
        for (size_t p = 0; p < parts.size(); ++p) {
            if (deep[p] != c || parts[p].nodes.empty()) continue;
            int columns = 1;
            for (int id : parts[p].nodes) columns = std::max(columns, columnOf(id) + 1);
            ShaderFrame f;
            f.id = g.nextId++;
            f.title = parts[p].title;
            f.text = parts[p].text;
            f.color = kShaderFrameColors[p % 8];
            f.x = left; f.y = top;
            f.w = columns * stepX - 50 + 2 * kFramePad;
            const float head = shaderFrameHead(f);
            std::vector<float> down((size_t)columns, top + head);
            for (int id : parts[p].nodes) {
                ShaderNode* n = findShaderNode(g, id);
                float& y = down[(size_t)columnOf(id)];
                n->x = left + kFramePad + columnOf(id) * stepX;
                n->y = y;
                y += shaderNodeHeight(*n) + gapY;
            }
            f.h = *std::max_element(down.begin(), down.end()) - gapY + kFramePad - top;
            top += f.h + 60;
            widest = std::max(widest, f.w);
            g.frames.push_back(f);
        }
        left += widest + 90;
    }
    std::map<int, float> loose;
    for (ShaderNode& n : g.nodes) if (!partOf.count(n.id)) { const int c = columnOf(n.id); n.x = left + c * stepX; n.y = loose[c]; loose[c] += shaderNodeHeight(n) + gapY; }
}

float shaderToSrgb(float v) { return (float)std::pow(std::clamp((double)v, 0.0, 1.0), 1 / 2.2); }
float shaderToLinear(float v) { return (float)std::pow(std::clamp((double)v, 0.0, 1.0), 2.2); }
std::string shaderColorKey(const std::string& material, int node, const std::string& input) { return "node:" + std::to_string(node) + ":" + input + ":" + material; }
namespace {
// What a node color key names: the node, and the input or the stop (-1 for an input).
struct NodeColorRef { const ShaderNode* node = nullptr; std::string input; int stop = -1; };
NodeColorRef nodeColorRef(const Part& part, const std::string& key) {
    NodeColorRef r;
    if (key.rfind("node:", 0) != 0) return r;
    const size_t a = key.find(':', 5), b = a == std::string::npos ? a : key.find(':', a + 1);
    if (b == std::string::npos) return r;
    int id = 0;
    if (std::from_chars(key.data() + 5, key.data() + a, id).ec != std::errc()) return r;
    const std::string input = key.substr(a + 1, b - a - 1), material = key.substr(b + 1);
    const Material* m = findMaterial(part, material);
    const ShaderNode* n = m ? findShaderNode(m->graph, id) : nullptr;
    if (!n) return r;
    if (!input.empty() && input[0] == '#') {
        int stop = -1;
        if (std::from_chars(input.data() + 1, input.data() + input.size(), stop).ec != std::errc() || stop < 0 || stop >= (int)n->stops.size()) return r;
        r.stop = stop;
    } else {
        const NodeDef* d = shaderNodeDef(n->type);
        const SocketDef* s = d ? shaderSocket(*d, input, false) : nullptr;
        if (!s || s->kind != SocketKind::Color || !s->editable) return r;
    }
    r.node = n;
    r.input = input;
    return r;
}
} // namespace
bool shaderColorAt(const Part& part, const std::string& key, unsigned& rgba) {
    const NodeColorRef r = nodeColorRef(part, key);
    if (!r.node) return false;
    std::array<float, 3> c;
    if (r.stop >= 0) c = {r.node->stops[r.stop][1], r.node->stops[r.stop][2], r.node->stops[r.stop][3]};
    else c = shaderInputValue(*r.node, *shaderSocket(*shaderNodeDef(r.node->type), r.input, false));
    auto byte = [](float v) { return (unsigned)std::lround(shaderToSrgb(v) * 255); };
    rgba = byte(c[0]) | byte(c[1]) << 8 | byte(c[2]) << 16 | 0xFF000000u;
    return true;
}
bool setShaderColorAt(Part& part, const std::string& key, unsigned rgba) {
    const NodeColorRef r = nodeColorRef(part, key);
    if (!r.node) return false;
    ShaderNode& n = const_cast<ShaderNode&>(*r.node); // the part itself isn't const here
    float c[3];
    for (int k = 0; k < 3; ++k) c[k] = shaderToLinear(((rgba >> (8 * k)) & 255) / 255.0f);
    if (r.stop >= 0) for (int k = 0; k < 3; ++k) n.stops[r.stop][1 + k] = c[k];
    else n.values[r.input] = {c[0], c[1], c[2]};
    return true;
}
void renameShaderColorLinks(Part& part, const std::string& from, const std::string& to) {
    const std::string tail = ":" + from;
    std::map<std::string, std::string> moved;
    for (auto it = part.colorLinks.begin(); it != part.colorLinks.end();) {
        const std::string& key = it->first;
        if (key.rfind("node:", 0) == 0 && key.size() > tail.size() && key.compare(key.size() - tail.size(), tail.size(), tail) == 0 &&
            std::count(key.begin(), key.end() - (long long)tail.size(), ':') == 2) {
            moved[key.substr(0, key.size() - tail.size()) + ":" + to] = it->second;
            it = part.colorLinks.erase(it);
        } else ++it;
    }
    part.colorLinks.insert(moved.begin(), moved.end());
}
namespace {
// This material in the saved part: by name, or, renamed since, the one in its place in the list whose name is gone.
const Material* savedMaterial(const Part& part, const Part& saved, const std::string& name) {
    if (const Material* m = findMaterial(saved, name)) return m;
    for (size_t i = 0; i < part.materials.size() && i < saved.materials.size(); ++i)
        if (part.materials[i].name == name && !findMaterial(part, saved.materials[i].name)) return &saved.materials[i];
    return nullptr;
}
std::string colorLinkOf(const Part& part, const std::string& material, int node, const std::string& input) {
    const auto it = part.colorLinks.find(shaderColorKey(material, node, input));
    return it == part.colorLinks.end() ? std::string() : it->second;
}
} // namespace
ShaderSaved shaderSinceSave(const Part& part, const Part& saved, const std::string& material, int node, const std::string& input) {
    const Material *m = findMaterial(part, material), *was = m ? savedMaterial(part, saved, material) : nullptr;
    const ShaderNode *n = m ? findShaderNode(m->graph, node) : nullptr, *o = was ? findShaderNode(was->graph, node) : nullptr;
    const NodeDef* d = n ? shaderNodeDef(n->type) : nullptr;
    if (!d || !o || o->type != n->type) return ShaderSaved::NotSaved;
    bool changed = false;
    for (const SocketDef& s : d->inputs) {
        if (!s.editable || (!input.empty() && input != s.name)) continue;
        const auto a = n->exprs.find(s.name), b = o->exprs.find(s.name);
        const std::string ea = a == n->exprs.end() ? "" : a->second, eb = b == o->exprs.end() ? "" : b->second;
        const std::string la = colorLinkOf(part, material, node, s.name), lb = colorLinkOf(saved, was->name, node, s.name);
        // One that follows an expression or a variable holds whatever that gives now.
        changed = changed || ea != eb || la != lb || (ea.empty() && la.empty() && shaderInputValue(*n, s) != shaderInputValue(*o, s));
    }
    if (input.empty()) {
        changed = changed || n->option != o->option || n->file != o->file || n->stops.size() != o->stops.size();
        for (size_t i = 0; !changed && i < n->stops.size(); ++i) {
            const std::string key = "#" + std::to_string(i), la = colorLinkOf(part, material, node, key);
            changed = la != colorLinkOf(saved, was->name, node, key) || n->stops[i][0] != o->stops[i][0] || (la.empty() && n->stops[i] != o->stops[i]);
        }
    }
    return changed ? ShaderSaved::Changed : ShaderSaved::Same;
}
bool resetShaderToSaved(Part& part, const Part& saved, const std::string& material, int node, const std::string& input) {
    if (shaderSinceSave(part, saved, material, node, input) != ShaderSaved::Changed) return false;
    const Material* was = savedMaterial(part, saved, material);
    const ShaderNode& o = *findShaderNode(was->graph, node);
    ShaderNode& n = const_cast<ShaderNode&>(*findShaderNode(findMaterial(part, material)->graph, node)); // the part itself isn't const here
    auto link = [&](const std::string& key) {
        const std::string var = colorLinkOf(saved, was->name, node, key);
        if (var.empty()) part.colorLinks.erase(shaderColorKey(material, node, key)); else part.colorLinks[shaderColorKey(material, node, key)] = var;
    };
    auto copy = [&](auto& to, const auto& from, const std::string& key) {
        if (const auto it = from.find(key); it != from.end()) to[key] = it->second; else to.erase(key);
    };
    for (const SocketDef& s : shaderNodeDef(n.type)->inputs) {
        if (!input.empty() && input != s.name) continue;
        copy(n.values, o.values, s.name);
        copy(n.exprs, o.exprs, s.name);
        link(s.name);
    }
    if (input.empty()) {
        for (size_t i = 0; i < std::max(n.stops.size(), o.stops.size()); ++i) link("#" + std::to_string(i));
        n.option = o.option; n.file = o.file; n.stops = o.stops;
    }
    return true;
}

// Each triangle corner's tangent, made as MikkTSpace does (Blender and the engines read normal maps with it): the mean
// over the triangles that share the corner's point, normal and UV, by their angle there. With one tangent per triangle the
// map had a step at every diagonal and row, which the smooth tangents it's read with turned into creases.
static std::vector<std::array<double, 3>> cornerTangents(const GameMesh& mesh) {
    std::vector<std::array<double, 3>> out(mesh.idx.size(), std::array<double, 3>{0, 0, 0});
    std::map<std::array<double, 9>, std::array<double, 3>> sums;
    std::vector<std::array<double, 9>> keys(mesh.idx.size());
    for (size_t t = 0; t + 2 < mesh.idx.size(); t += 3) {
        const Vert* v[3] = {&mesh.verts[mesh.idx[t]], &mesh.verts[mesh.idx[t + 1]], &mesh.verts[mesh.idx[t + 2]]};
        const double du1 = v[1]->uv[0] - v[0]->uv[0], dv1 = v[1]->uv[1] - v[0]->uv[1], du2 = v[2]->uv[0] - v[0]->uv[0], dv2 = v[2]->uv[1] - v[0]->uv[1];
        const double r = du1 * dv2 - du2 * dv1;
        for (int k = 0; k < 3; ++k) {
            const Vert &c = *v[k], &a = *v[(k + 1) % 3], &b = *v[(k + 2) % 3];
            keys[t + k] = {c.p[0], c.p[1], c.p[2], c.n[0], c.n[1], c.n[2], c.uv[0], c.uv[1], r < 0 ? -1.0 : 1.0};
            if (r == 0) continue;
            double T[3], aa = 0, bb = 0, ab = 0, tn = 0, tt = 0;
            for (int i = 0; i < 3; ++i) {
                T[i] = ((v[1]->p[i] - v[0]->p[i]) * dv2 - (v[2]->p[i] - v[0]->p[i]) * dv1) / r;
                const double ea = a.p[i] - c.p[i], eb = b.p[i] - c.p[i];
                aa += ea * ea; bb += eb * eb; ab += ea * eb;
                tn += T[i] * c.n[i];
            }
            for (int i = 0; i < 3; ++i) { T[i] -= c.n[i] * tn; tt += T[i] * T[i]; }
            if (tt < 1e-40 || aa < 1e-30 || bb < 1e-30) continue;
            const double angle = std::acos(std::clamp(ab / std::sqrt(aa * bb), -1.0, 1.0)) / std::sqrt(tt);
            std::array<double, 3>& sum = sums[keys[t + k]];
            for (int i = 0; i < 3; ++i) sum[i] += T[i] * angle;
        }
    }
    for (size_t i = 0; i < out.size(); ++i) {
        auto it = sums.find(keys[i]);
        if (it == sums.end()) continue;
        const std::array<double, 3>& s = it->second;
        const double l = std::sqrt(s[0] * s[0] + s[1] * s[1] + s[2] * s[2]);
        if (l > 1e-12) out[i] = {s[0] / l, s[1] / l, s[2] / l};
    }
    return out;
}

std::vector<BakeTexel> bakeTexels(const GameMesh& mesh, int size, const std::function<int(int face)>& materialOf) {
    std::vector<BakeTexel> out;
    if (size <= 0) return out;
    const std::vector<std::array<double, 3>> tangents = cornerTangents(mesh);
    std::vector<unsigned char> taken(size_t(size) * size, 0);
    for (size_t t = 0; t + 2 < mesh.idx.size(); t += 3) {
        const Vert* v[3] = {&mesh.verts[mesh.idx[t]], &mesh.verts[mesh.idx[t + 1]], &mesh.verts[mesh.idx[t + 2]]};
        const int face = t / 3 < mesh.triFace.size() ? mesh.triFace[t / 3] : -1;
        const int material = materialOf(face);
        // Corners in pixels, rows going down.
        double X[3], Y[3];
        for (int k = 0; k < 3; ++k) { X[k] = v[k]->uv[0] * size; Y[k] = (1 - v[k]->uv[1]) * size; }
        const double area = (X[1] - X[0]) * (Y[2] - Y[0]) - (X[2] - X[0]) * (Y[1] - Y[0]);
        if (std::abs(area) < 1e-12) continue;
        // The UV tangent frame: how the position moves with u and with v.
        double e1[3], e2[3];
        for (int k = 0; k < 3; ++k) { e1[k] = v[1]->p[k] - v[0]->p[k]; e2[k] = v[2]->p[k] - v[0]->p[k]; }
        const double du1 = v[1]->uv[0] - v[0]->uv[0], dv1 = v[1]->uv[1] - v[0]->uv[1], du2 = v[2]->uv[0] - v[0]->uv[0], dv2 = v[2]->uv[1] - v[0]->uv[1];
        const double r = du1 * dv2 - du2 * dv1;
        double flatT[3], B[3];
        for (int k = 0; k < 3; ++k) { flatT[k] = (e1[k] * dv2 - e2[k] * dv1) / r; B[k] = (e2[k] * du1 - e1[k] * du2) / r; }
        double longest = 0;
        for (int k = 0; k < 3; ++k) {
            const Vert* a = v[k]; const Vert* c = v[(k + 1) % 3];
            longest = std::max(longest, std::sqrt((a->p[0] - c->p[0]) * (a->p[0] - c->p[0]) + (a->p[1] - c->p[1]) * (a->p[1] - c->p[1]) + (a->p[2] - c->p[2]) * (a->p[2] - c->p[2])));
        }
        const int x0 = std::max(0, (int)std::floor(std::min({X[0], X[1], X[2]}))), x1 = std::min(size - 1, (int)std::ceil(std::max({X[0], X[1], X[2]})));
        const int y0 = std::max(0, (int)std::floor(std::min({Y[0], Y[1], Y[2]}))), y1 = std::min(size - 1, (int)std::ceil(std::max({Y[0], Y[1], Y[2]})));
        for (int y = y0; y <= y1; ++y)
            for (int x = x0; x <= x1; ++x) {
                const size_t pixel = size_t(y) * size + x;
                if (taken[pixel]) continue;
                const double px = x + 0.5, py = y + 0.5;
                // Barycentric weights of the pixel's center.
                const double w1 = ((px - X[0]) * (Y[2] - Y[0]) - (X[2] - X[0]) * (py - Y[0])) / area;
                const double w2 = ((X[1] - X[0]) * (py - Y[0]) - (px - X[0]) * (Y[1] - Y[0])) / area;
                const double w0 = 1 - w1 - w2;
                if (w0 < -1e-9 || w1 < -1e-9 || w2 < -1e-9) continue;
                taken[pixel] = 1;
                BakeTexel b;
                double n[3], len = 0;
                for (int k = 0; k < 3; ++k) {
                    b.p[k] = float(v[0]->p[k] * w0 + v[1]->p[k] * w1 + v[2]->p[k] * w2);
                    n[k] = v[0]->n[k] * w0 + v[1]->n[k] * w1 + v[2]->n[k] * w2;
                    len += n[k] * n[k];
                }
                len = std::sqrt(std::max(len, 1e-30));
                for (int k = 0; k < 3; ++k) n[k] /= len;
                // The tangent made square to the normal, and which way the bitangent turns from cross(n, t).
                double T[3];
                for (int k = 0; k < 3; ++k) T[k] = tangents[t][k] * w0 + tangents[t + 1][k] * w1 + tangents[t + 2][k] * w2;
                if (T[0] * T[0] + T[1] * T[1] + T[2] * T[2] < 1e-12) std::copy(flatT, flatT + 3, T); // they cancel out
                const double tn = T[0] * n[0] + T[1] * n[1] + T[2] * n[2];
                double tt[3] = {T[0] - n[0] * tn, T[1] - n[1] * tn, T[2] - n[2] * tn};
                double tl = std::sqrt(tt[0] * tt[0] + tt[1] * tt[1] + tt[2] * tt[2]);
                if (tl < 1e-20) { tt[0] = std::abs(n[0]) < 0.9 ? 1 : 0; tt[1] = std::abs(n[0]) < 0.9 ? 0 : 1; tt[2] = 0; tl = 1; }
                const double c[3] = {n[1] * tt[2] - n[2] * tt[1], n[2] * tt[0] - n[0] * tt[2], n[0] * tt[1] - n[1] * tt[0]};
                b.sign = c[0] * B[0] + c[1] * B[1] + c[2] * B[2] < 0 ? -1.0f : 1.0f;
                for (int k = 0; k < 3; ++k) { b.n[k] = float(n[k]); b.t[k] = float(tt[k] / tl); }
                b.uv[0] = float(px / size);
                b.uv[1] = float(1 - py / size);
                b.material = material;
                b.reach = float(0.5 * longest);
                b.pixel = (int)pixel;
                b.face = face;
                b.tri = int(t / 3);
                b.w[0] = float(w1); b.w[1] = float(w2);
                out.push_back(b);
            }
    }
    return out;
}

void dilateMap(std::vector<float>& image, std::vector<unsigned char>& mask, int size, int channels, int passes) {
    std::vector<size_t> grow;
    for (int pass = 0; pass < passes; ++pass) {
        grow.clear();
        for (int y = 0; y < size; ++y)
            for (int x = 0; x < size; ++x) {
                const size_t i = size_t(y) * size + x;
                if (mask[i]) continue;
                const bool any = (x > 0 && mask[i - 1] == 1) || (x + 1 < size && mask[i + 1] == 1) || (y > 0 && mask[i - size] == 1) || (y + 1 < size && mask[i + size] == 1);
                if (any) grow.push_back(i);
            }
        if (grow.empty()) return;
        for (size_t i : grow) {
            const int x = int(i % size), y = int(i / size);
            float sum[16] = {}; // channels <= 16
            int n = 0;
            auto take = [&](size_t j) { if (mask[j] != 1) return; for (int c = 0; c < channels; ++c) sum[c] += image[j * channels + c]; ++n; };
            if (x > 0) take(i - 1);
            if (x + 1 < size) take(i + 1);
            if (y > 0) take(i - size);
            if (y + 1 < size) take(i + size);
            for (int c = 0; c < channels; ++c) image[i * channels + c] = sum[c] / n;
            mask[i] = 2; // filled this pass: read as filled from the next
        }
        for (size_t i : grow) mask[i] = 1;
    }
}

} // namespace anvil