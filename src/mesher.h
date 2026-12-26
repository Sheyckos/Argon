// Derives the game mesh and UVs from a build: edges are divided first, faces fill in to match.
#pragma once
#include "model.h"
#include <array>
#include <cstdint>

namespace anvil {

struct Vert {
    double p[3], n[3];
    double flat[2]; // unwrapped position in real-world meters
    double uv[2];   // final atlas coordinate
};

struct Island {
    std::string id;
    int face = -1;
    double w = 0, h = 0;
    int px = 0, py = 0, pw = 0, ph = 0;
};

struct EdgeInfo {
    std::string key;
    std::vector<std::array<double, 3>> poly;
    bool seam = true;
    bool wallSeam = false; // the same surface on both sides: it only opens that surface, so it isn't a real edge of the shape
    bool smooth = false;   // its two faces meet without a crease (a fillet's rim): the CAD view draws it dashed, as SolidWorks does
    bool open = false;     // a surface body's free edge: one face, and not that face's own seam. Keyed "<root> | (open)"
};
inline const char* const kOpenEdgeSide = "(open)"; // the other side of an open edge's key

// A polygon of the modeling view: a quad where the shape makes one, an n-gon where it doesn't (the user would rather
// choose an n-gon's edge flow later than undo a poor one), a triangle only where nothing else fits, like a cone's tip.
struct Poly {
    std::vector<uint32_t> v; // corners in order
    int n = 0;               // v.size()
    int face = -1;
};

struct FaceStat {
    std::string id, root, feature, surface;
    Material material; // the face's own, else its feature's, else Default (faceMaterial)
    int sides = 0; // effective segments per 360 degrees, 0 for planes
    int tris = 0;
    double stretch = 0; // largest triangle area error of this face's UVs, as a fraction
    bool developable = true;
    int sheet = 0; // which surface body it's on, 0 for a solid's: bodies lying on each other stay apart in checks and exports
};

struct GameMesh {
    bool ok = false;
    std::vector<std::pair<std::string, double>> phaseMs; // how long each step of meshing took, for the log
    std::vector<Vert> verts;
    std::vector<uint32_t> idx;
    std::vector<int> triFace, triIsland;
    std::vector<int> triCell; // which grid cell of its face a triangle came from, -1 for ring strips
    std::vector<Poly> polys;  // the same surface as idx, with triangle pairs merged into quads
    std::vector<Island> islands;
    std::vector<EdgeInfo> edges;
    std::vector<std::array<double, 6>> cutSegs; // drawn seams in 3D
    std::vector<FaceStat> faces;
    int atlas = 0;
    Skeleton skeleton; // the build's, for the FBX
    double pxPerMeter = 1024; // the evaluated density this mesh was unwrapped at
    std::vector<Issue> issues;
};

struct MeshCheck {
    int openEdges = 0, nonManifoldEdges = 0, flippedEdges = 0, uvOverlaps = 0, islandOverlaps = 0;
    int boundaryEdges = 0; // mesh edges along a surface body's open edges: open on purpose, so not counted in openEdges
    bool hasSurfaces = false; // some faces belong to surface bodies, so the volume means nothing
    double overlapDepthPx = 0; // deepest UV overlap, in atlas pixels
    double maxDensityError = 0; // developable faces only, as a fraction
    double volume = 0;
    std::vector<std::array<double, 6>> openSamples, nonManifoldSamples, flippedSamples; // first few, for diagnosis
    std::string overlapSample; // first UV overlap: islands and depth in pixels
    bool closed() const { return openEdges == 0 && nonManifoldEdges == 0 && flippedEdges == 0; }
};

GameMesh buildMesh(const Part& part, const Build& build);
// UVs for a quad mesh made elsewhere (the feature layout): each polygon names its face in build.faces, the vertices hold
// positions and normals. Sets everything buildMesh would: islands, seams, edges, face stats. False if it couldn't.
bool unwrapLayoutMesh(const Build& build, GameMesh& mesh);
MeshCheck checkMesh(const Part& part, const GameMesh& mesh);
uint64_t meshHash(const GameMesh& mesh);

// How usable a face's polygons are as modelling topology, the way a modeller judges it. At each point, the polygons
// round it are compared with what the surface's angle there asks for (angle / 90 degrees: 4 inside a face, 2 along a
// straight edge, 1 at a right-angle corner): more than three quarters off is an irregular point (a pole), nearly two
// more is a fan. A sliver is a quad with a corner under 25 degrees. A cone's tip and a sphere's pole count like any
// other point.
struct TopoStat {
    int quads = 0, tris = 0, ngons = 0;
    int irregular = 0; // points with another number of polygons round them than their angle asks for
    int fans = 0;      // of those, points with two or more too many
    int slivers = 0;   // quads with a corner under 25 degrees
    int maxAround = 0; // the most polygons round any one point
    int score() const { return tris + irregular + 4 * fans + 2 * slivers; } // lower is better; 0 is a clean grid
};
std::vector<TopoStat> topologyQuality(const GameMesh& mesh); // one per face, in mesh.faces order
bool writeGlb(const GameMesh& mesh, const std::string& path, std::string* error = nullptr);
// Baked maps for the materials that use nodes: image files beside the FBX (names relative to it), each empty when
// not baked. Linked so Blender's importer wires them into its Principled BSDF.
struct FbxTextures {
    std::string baseColor, metallic, roughness, emission, normal;
    bool everyMaterial = false; // linked to every material, not only those with nodes: left-out features are baked in (detail.h)
    bool empty() const { return baseColor.empty() && metallic.empty() && roughness.empty() && emission.empty() && normal.empty(); }
};
bool writeFbx(const GameMesh& mesh, const std::string& path, std::string* error = nullptr, bool quads = true, const FbxTextures* textures = nullptr);

} // namespace anvil
