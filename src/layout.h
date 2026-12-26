// Experimental mesher of Docs/QuadPlan.md: a coarse all-quad layout (patches) built from the part's structure,
// with one count per chord (a row of opposite patch sides, like an edge loop), so the result is quads by construction.
// P1 handles 2.5D parts only: every flat face square to one direction D, every other face a wall along D, each wall
// running between exactly two levels. Anything else is reported as unsupported, never meshed badly.
#pragma once
#include "mesher.h"
#include <atomic>

namespace anvil {

struct LayoutReport {
    bool ok = false;
    std::string why;               // why it isn't supported, or failed
    std::string note;              // what the layout changed from what was asked (an odd side count made even)
    int regions = 0, profiles = 0; // flat faces, and wall outlines in 2D
    int patches = 0, chords = 0;
    int quads = 0, verts = 0;
    int openEdges = 0;             // edges not shared by exactly two quads: must be 0
    std::map<int, int> valence;    // how many points have each number of edges round them
    int poleSum = 0;               // sum of |4 - valence|
    int poleNeed = 0;              // |sum of (4 - valence)| = 4 * |Euler characteristic|: the poles the shape itself needs
    int excess() const { return poleSum - poleNeed; } // poles beyond what the shape needs; 0 is the best possible
    // As a modeller counts: at each point, the quads in each smooth sector (between sharp edges) against that sector's
    // angle / 90 degrees. Sharp corners that need fewer or more quads aren't counted; poles in smooth areas are.
    int coarse = 0;       // quads whose middle lies far off the surface for their size: too few divisions there
    int irregular = 0;    // points off
    int irregularSum = 0; // by how many quads in all
    int worst = 0;        // the most any one point is off
};

// The layout mesh: polys are quads, verts carry positions and normals (UVs are not done yet).
GameMesh layoutMesh(const Part& part, const Build& build, LayoutReport& report);
// The feature-built layout (v4, src/flayout.cpp): every face a grid of its own feature's lines, with UVs.
// cancel: set from another thread, it gives up soon (report.why "cancelled"): its part has changed meanwhile.
GameMesh featureLayoutMesh(const Part& part, const Build& build, LayoutReport& report, const std::atomic<bool>* cancel = nullptr);
// The field-guided layout (src/qfield.cpp, experimental): no templates, a cross field over the whole part aligned to its
// kernel edges, poles at its singular points, patches cut by lines traced through it. report.patches = regions,
// chords = traced lines, coarse = patches whose map folded, irregular = regions that aren't four-cornered discs.
// view: if given, filled with the cross field to look at (FieldView), even when the layout then fails.
struct FieldView {
    std::vector<float> p;          // triangles, 3 floats a corner, just off the surface
    std::vector<float> n;          // their normals, 3 floats a corner
    std::vector<unsigned char> c;  // their colours, 3 bytes a corner: hue is the field's direction (four times round),
                                   // traced lines black, poles dark
    bool empty() const { return p.empty(); }
};
GameMesh fieldLayoutMesh(const Part& part, const Build& build, LayoutReport& report, FieldView* view = nullptr,
                         const std::atomic<bool>* cancel = nullptr);

} // namespace anvil
