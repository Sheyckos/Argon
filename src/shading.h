// Shader nodes: what each node type has, editing a graph, and turning graphs into GLSL for the path tracer.
// The graph itself is ShaderGraph, in model.h, kept in each Material. See Design.md, "Shading nodes".
#pragma once
#include "model.h"
#include <functional>
#include <set>
#include <string>
#include <vector>

namespace anvil {

enum class SocketKind { Float, Color, Vector, Shader };
struct SocketDef {
    const char* name;
    SocketKind kind;
    float def[3];
    // An input with nothing linked: false when its default is implicit (a texture's position, the surface normal)
    // rather than a value to type.
    bool editable = true;
    float lo = -1e9f, hi = 1e9f; // the range a value box allows
};
struct NodeDef {
    const char* type;
    const char* label;
    const char* category; // the Add menu's groups: Input, Shader, Texture, Color, Vector, Converter, Output
    std::vector<SocketDef> inputs, outputs;
    std::vector<const char*> options; // the node's choices, when it has some (Math's operations...)
    const char* tip;
};
const std::vector<NodeDef>& shaderNodeDefs();
const NodeDef* shaderNodeDef(const std::string& type);
const SocketDef* shaderSocket(const NodeDef& def, const std::string& name, bool output);
const char* const* shaderCategories(int& count);

ShaderNode* findShaderNode(ShaderGraph& g, int id);
const ShaderNode* findShaderNode(const ShaderGraph& g, int id);
// A new node of this type at (x, y), with its defaults. Returns its id, 0 for an unknown type.
int addShaderNode(ShaderGraph& g, const std::string& type, float x, float y);
void removeShaderNode(ShaderGraph& g, int id);
// Joins an output to an input, replacing what the input had. False, with why, for a loop, a shader into a value, a
// value into a shader, or a socket that doesn't exist.
bool linkShaderNodes(ShaderGraph& g, int from, const std::string& fromSocket, int to, const std::string& toSocket, std::string* why);
void unlinkShaderInput(ShaderGraph& g, int to, const std::string& toSocket);
const ShaderLink* shaderLinkInto(const ShaderGraph& g, int to, const std::string& toSocket);
// These nodes and every node that feeds them, all the way up.
std::set<int> shaderUpstream(const ShaderGraph& g, std::set<int> nodes);
// And every node they feed, all the way down.
std::set<int> shaderDownstream(const ShaderGraph& g, std::set<int> nodes);
// An output's links in the order of its hub's points: the user's (ShaderLink::place), those added since last, else by
// the height of the inputs they reach.
std::vector<const ShaderLink*> shaderLinksFrom(const ShaderGraph& g, int node, const std::string& socket);
// The next real node along a link, passing the reroute points that offer no choice: dir 1 where it goes, -1 where it comes from.
int shaderLinkEnd(const ShaderGraph& g, const ShaderLink& link, int dir);
// Walking a graph with the arrow keys, always on one path. dx 1 goes on toward what node `at` feeds, -1 toward what
// feeds it, stopping only where there's a choice: at its points when several are linked, then at a hub's, where dy picks
// the one above (-1) or below (1). Against the way it came it goes straight back. Returns the node it stands on.
struct ShaderWalk {
    int node = 0;
    enum Stop { OnNode, OnPoint, OnHub } stop = OnNode;
    int side = 0;                       // of the point or hub: 1 an output, -1 an input
    std::string socket;                 // the point, or the hub's output
    int to = 0; std::string toSocket;   // the hub's chosen link, by the input it feeds
    int dir = 0; std::vector<int> back; // the nodes it came by, all in this direction
    std::map<std::pair<int, int>, std::string> points;                     // each node and side's last choice, offered first again
    std::map<std::pair<int, std::string>, std::pair<int, std::string>> hubs; // and each hub's
};
int shaderWalk(const ShaderGraph& g, ShaderWalk& walk, int at, int dx, int dy);
// Reroute points: a wire's corner, or its fork. One type per kind of value, which follows what is linked in; they aren't
// in shaderNodeDefs, but shaderNodeDef knows them.
bool isReroute(const std::string& type);
const char* rerouteType(SocketKind kind);
// A reroute point put on a link, centered at (x, y). Returns its id. Deleting one joins its wires again.
int rerouteShaderLink(ShaderGraph& g, size_t link, float x, float y);
// What really feeds an input, past any reroute points: the link that leaves that node.
const ShaderLink* shaderSourceInto(const ShaderGraph& g, int to, const std::string& toSocket);
// The input a node is mostly about, as Substance Designer's primary input; null when it has none.
const SocketDef* shaderMainInput(const NodeDef& def);
// The input (or output) of a new node that a wire of this kind goes to; null when none can take it.
const SocketDef* shaderFittingSocket(const NodeDef& def, SocketKind kind, bool output);
// What a node is called: the user's name for it, else its type's.
std::string shaderNodeName(const ShaderNode& n);
// Pinned to the Materials tab: one input of a node, or with an empty input the whole node.
bool shaderPinned(const ShaderGraph& g, int node, const std::string& input);
void pinShader(ShaderGraph& g, int node, const std::string& input, bool on);
// Against the part as last saved, for one input or, empty, all a node holds: its inputs, option, stops and image, and
// the variables its colors follow. Its name, place, links and pins aren't values.
enum class ShaderSaved { NotSaved, Same, Changed };
ShaderSaved shaderSinceSave(const Part& part, const Part& saved, const std::string& material, int node, const std::string& input);
// Back to those saved values; false when there are none or they're the same.
bool resetShaderToSaved(Part& part, const Part& saved, const std::string& material, int node, const std::string& input);
// An input's value while unlinked: its own, else the node type's default.
std::array<float, 3> shaderInputValue(const ShaderNode& n, const SocketDef& s);
// A Principled BSDF into a Material Output, holding the material's plain values: where Use nodes starts.
ShaderGraph defaultShaderGraph(const Material& m);
// The Principled BSDF feeding the output directly, if there is one.
const ShaderNode* outputPrincipled(const ShaderGraph& g);
// Its own values into the material's plain fields, which the raster view and exports use.
void syncPlainFromGraph(Material& m);

// Lays a graph out as frames, one per part of it, each behind its nodes: inside a frame, nodes go one column after what
// feeds them; frames go right of the earlier ones that feed them. Nodes in no part (the surface and output) end at the right.
struct ShaderPart { std::string title, text; std::vector<int> nodes; };
void frameShaderParts(ShaderGraph& g, const std::vector<ShaderPart>& parts);
// How tall a node is drawn, near enough to lay a graph out; its width is kShaderNodeWidth. In canvas units.
const float kShaderNodeWidth = 190, kShaderRow = 26, kRerouteSize = 16;
float shaderNodeHeight(const ShaderNode& n);
float shaderNodeWidth(const ShaderNode& n); // a reroute point is kRerouteSize both ways
float shaderSocketY(const ShaderNode& n, const std::string& socket, bool output); // a socket's height on the canvas, near enough to order links
// Room for a frame's title and text above its nodes, the text wrapped to the frame's width.
float shaderFrameHead(const ShaderFrame& f);
// The frames' colors to pick from: Substance Designer's node colors.
extern const unsigned kShaderFrameColors[8];

// GLSL for these graphs: `void nodeMaterial(int g, vec3 P, vec3 N, vec3 V, vec2 UV, inout Bsdf b)` running graph g,
// and the helpers it needs. Every unlinked input reads its value from prm[] (params), so changing a value doesn't
// change the code and nothing recompiles; only changing the graph's shape does. Expressions are worked out with the
// part's variables; one that doesn't read is an error, and its value stays.
struct ShaderCode {
    std::string glsl;
    std::vector<float> params;
    std::vector<std::string> errors;
    std::vector<std::string> images; // Image Texture files, by the index the code reads them at
};
// previews: a graph's Ctrl+Shift+click preview replaces its surface (the views); off for bakes and exports.
ShaderCode shaderCode(const Part& part, const std::vector<const ShaderGraph*>& graphs, bool previews = false);
// A graph with every node type in use, all feeding the output: for checks, and to see what nodes can do.
ShaderGraph shaderShowcaseGraph();
// Painted steel worn at its edges, as a game prop: paint chipped to bare shiny metal where Edge Wear finds outside
// edges, rust in blotches and gathered in inside corners, grime, and the paint layer's thickness as a bump. In mm.
ShaderGraph shaderWornPaintGraph();
// Cast concrete: clouds of tone, air pockets, ragged spalls, hairline cracks, chipped corners, and the stains water leaves
// under edges (Water Streaks). Its Size value scales it all; 1 is a real wall, in mm.
ShaderGraph shaderConcreteGraph();
ShaderGraph shaderGalvanizedGraph(); // hot-dip galvanized steel: spangles with their own shade, gloss and tilt

// src/weathered.cpp, all in mm, each with a Size value that scales it whole:
ShaderGraph shaderRustGraph();          // steel rusted all over: brown to orange, scaled and pitted
ShaderGraph shaderRustLeaksGraph();     // pale painted steel, rust patches through it, and rust running down from them and from edges
ShaderGraph shaderScratchedMetalGraph(); // bare steel: fine and deep scratches, edges rubbed bright
ShaderGraph shaderScratchedPaintGraph(); // painted steel: scratches down to the metal, paint worn off at edges
ShaderGraph shaderWeatheredWoodGraph(); // an old board: grain wrapped round knots, splits, grayed
ShaderGraph shaderPaintedWoodGraph();   // the same board, its paint cracked and mostly peeled

// Node colors are linear, as Blender's; pickers show sRGB. The one conversion, both ways.
float shaderToSrgb(float v);
float shaderToLinear(float v);
// A node's color input, or a Color Ramp stop as "#<index>", as a key for the color picker and Part::colorLinks:
// "node:<node id>:<input>:<material>". Only the part's own materials.
std::string shaderColorKey(const std::string& material, int node, const std::string& input);
// The color there as sRGB RGBA, opaque; false when the key isn't a node color that exists. And setting it (its
// opacity ignored).
bool shaderColorAt(const Part& part, const std::string& key, unsigned& rgba);
bool setShaderColorAt(Part& part, const std::string& key, unsigned rgba);
// A material renamed: the links of its node colors follow it.
void renameShaderColorLinks(Part& part, const std::string& from, const std::string& to);

// --- Baking node materials into the game mesh's UV atlas, for exports (see Design.md, "Baking") ---
struct GameMesh;
// One atlas texel to bake: where it is on the part (meters), its smooth normal, its UV tangent and the bitangent's
// sign (as MikkTSpace, so Blender's Normal Map node reads it back), its UV, and its triangle's material index.
struct BakeTexel {
    float p[3], n[3], t[3], uv[2];
    float sign = 1;
    float reach = 0; // how far the true surface can be from p along n: half its triangle's longest edge (a chord's sag is less)
    int material = 0;
    int pixel = 0; // y * size + x, rows from the top as image files have them
    int face = -1; // the game mesh's face it's on
    int tri = -1;  // and its triangle, with the place on it: the weights of its second and third corners
    float w[2] = {0, 0};
};
// The texels whose centers the game mesh's triangles cover, one per texel (the first triangle wins).
std::vector<BakeTexel> bakeTexels(const GameMesh& mesh, int size, const std::function<int(int face)>& materialOf);
// Grows the filled pixels (mask 1) out over the empty ones by `passes` pixels, each taking its filled neighbors' mean,
// so texture filtering and mipmaps don't pull the background into the islands' edges. channels: floats per pixel.
void dilateMap(std::vector<float>& image, std::vector<unsigned char>& mask, int size, int channels, int passes);

} // namespace anvil
