#pragma once
// Surfaces that continue the faces beside them: a blend between two edges, up to G3, and a fill of a closed loop of edges.
// Kernel shapes only, no Part or Feature, so anything (fillets included) can call it. See Design.md, "Fill and blend surfaces".
#include <BRepAdaptor_Surface.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <gp_Vec.hxx>
#include <gp_XYZ.hxx>
#include <string>
#include <vector>

namespace anvil {

// How a surface leaves a face at a point, going straight (a geodesic) along a direction of its tangent plane: x(s) = p +
// s d1 + s^2/2 d2 + s^3/6 d3. Two surfaces whose jets agree all along an edge are G1, G2, G3 there, by how many agree.
struct FaceJet {
    gp_XYZ p, n, d1, d2, d3; // n: the surface's own normal, unit
    double k = 0, dk = 0;    // the curvature that way, against n, and its rate of change along the way
};

// A surface's normal, unit, by its own parameters (no face turns it). Where the surface closes to a point (a ball's pole, a
// cone's tip) it's the middle of the normals all round it. Zero only where there's none at all. point: the place, when asked.
gp_Vec normalOn(const BRepAdaptor_Surface& s, double u, double v, gp_Pnt* point = nullptr);

// An edge and the face beside it that a surface continues; no face, and it's only touched. contact: 0 touches, 1 tangent, 2 same curvature, 3 same rate of change of it.
struct PatchSide {
    TopoDS_Edge edge;
    TopoDS_Face face;
    int contact = 1;
};
// Where along the edge (0 to 1 of its parameters), leaving the face square to the edge. False where the face has no normal there.
bool jetAcross(const TopoDS_Edge& edge, const TopoDS_Face& face, double at, FaceJet& jet);
// Of the faces an edge has, the one whose continuation heads for `goal`: what a pick on a solid's edge most likely means.
TopoDS_Face faceTowards(const TopoDS_Edge& edge, const std::vector<TopoDS_Face>& faces, const gp_XYZ& goal);
gp_XYZ middleOf(const std::vector<PatchSide>& sides);

// The worst mismatch between a finished patch and the faces it continues, measured on the surfaces themselves.
struct PatchFit {
    double gap = 0;       // distance
    double angle = 0;     // degrees between the normals
    double curvature = 0; // difference of curvature across the edge (1 / length)
    double rate = 0;      // difference of its rate of change (1 / length^2)
};
PatchFit measurePatch(const std::vector<PatchSide>& sides, const std::vector<TopoDS_Face>& patch, int samples = 24);

// A surface from one chain of edges to another. Each chain is smooth, open or closed, both the same. pull: how far it keeps
// each face's direction, 1 a natural length. turned: joins them the other way round. One face per stretch, in order.
// Returns what's wrong, empty when made.
std::string blendBetween(const std::vector<PatchSide>& first, const std::vector<PatchSide>& second, double pull1, double pull2, bool turned, double size,
                         std::vector<TopoDS_Face>& out);
// A surface inside a closed loop of edges, any number of them (contact up to 2).
std::string fillLoop(const std::vector<PatchSide>& sides, double size, std::vector<TopoDS_Face>& out);

} // namespace anvil
