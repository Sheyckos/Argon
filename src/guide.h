// Sweeps that answer what the naming asks of a kernel maker, and the sweep along a path with guide curves.
#pragma once
#include <TopTools_DataMapOfShapeListOfShape.hxx>
#include <TopTools_ListOfShape.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Shape.hxx>
#include <TopoDS_Wire.hxx>
#include <gp_Dir.hxx>
#include <gp_XYZ.hxx>
#include <array>

#include <string>
#include <vector>

struct SweepMaker {
    TopoDS_Shape shape, first, last;
    TopTools_DataMapOfShapeListOfShape made;
    TopTools_ListOfShape none;
    const TopoDS_Shape& Shape() const { return shape; }
    const TopoDS_Shape& FirstShape() const { return first; }
    const TopoDS_Shape& LastShape() const { return last; }
    const TopTools_ListOfShape& Generated(const TopoDS_Shape& edge) const { return made.IsBound(edge) ? made.Find(edge) : none; }
};

// A loft through `profiles` (one wire each, all open or all closed, `normals` their planes') with SolidWorks' settings.
// Between guides it keeps the plain loft's shape as much as it can. Error message without the feature's id, or empty.
struct LoftOptions {
    enum { None, Direction, Normal, Face, Curvature, Default }; // Default: as a parabola through the three profiles nearest that end
    struct End { // how it leaves an end profile, or with `guide`, its guides
        int type = None;
        double length = 1, angle = 0; // how strongly, and radians it leans outward
        bool flip = false;            // the other way, or with Face and Curvature the next face
        gp_XYZ dir{0, 0, 0};
        std::vector<std::pair<gp_XYZ, double>> lengths; // at some of the profile's corners, a length of their own
    } start, end;
    std::vector<End> guideEnds; // for each guide, or empty
    enum { Global, ToGuide, ToSharp, ToEdge };
    int influence = Global; // how far round the outline a guide pulls
    std::vector<TopoDS_Wire> guides;
    std::vector<std::pair<bool, gp_XYZ>> starts; // for each profile, or empty: whether the corner the loft runs from is chosen, and where it is. Guides decide instead where there are any
    std::vector<std::vector<gp_XYZ>> connectors; // each, a place on every profile's outline, in their order: the loft runs from one to the next. Without guides, the first is where closed outlines start
    TopoDS_Wire center;              // null: none. The sections between the profiles turn with it
    int sections = 0;                // with a centerline: how many stretches it's worked out in. 0: as many as it takes to be exact
    mutable std::vector<std::vector<std::array<double, 3>>> rings; // out, with a centerline: the outline at each section, for drawing
    std::vector<TopoDS_Face> faces;  // the part's, for Face and Curvature
    bool closed = false, micro = false, merge = false; // back to the first profile; 10 times finer; one face where neighbors run on smoothly
    double thin = 0; // a wall this thick in the profiles' planes; 0: none
    double thin2 = 0; // with thinSide 3, the thickness inward
    int thinSide = 0; // 0 outward, 1 inward, 2 half each way, 3 each way its own
    bool plain() const { // the kernel's own loft does it
        for (const auto& s : starts) if (s.first) return false;
        return guides.empty() && connectors.empty() && center.IsNull() && !start.type && !end.type && !closed && !micro && !merge && !(thin > 0);
    }
};
struct LoftMaker {
    struct Side { TopoDS_Shape face; int number, piece; const char* kind; }; // number: round the profile, from 1; piece: along the loft, from 1; kind: side, or a thin one's other wall or edge
    TopoDS_Shape shape, first, last;
    std::vector<Side> sides;
};
std::string guidedLoft(const std::vector<TopoDS_Wire>& profiles, const std::vector<gp_Dir>& normals, bool solid, const LoftOptions& options, LoftMaker& out);

constexpr int kMaxGuides = 3;
// Sweeps `profile` (a face or a compound of faces for a solid, else a wire) along `spine`, resized to keep touching every
// guide: one turns and scales it, two opposite ones scale it between them, two at an angle or three stretch it.
// `normal` is the profile's plane's. The sweep stops where a guide stops. Error message, without the feature's id, or empty.
std::string guidedSweep(const TopoDS_Shape& profile, bool solid, const gp_Dir& normal, const TopoDS_Wire& spine, const std::vector<TopoDS_Wire>& guides, SweepMaker& out);
