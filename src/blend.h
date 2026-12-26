#pragma once
// Fillets and chamfers (blend.cpp), and the few pieces they share with the rest of the model's build (model.cpp).
#include "model.h"
#include <functional>
#include <Geom_Curve.hxx>
#include <gp_Pnt.hxx>
#include <gp_Pnt2d.hxx>
#include <gp_Vec.hxx>
#include <gp_XYZ.hxx>
#include <TopoDS_Face.hxx>

namespace anvil {
// Builds the feature's blend into shape and faces, or says why it can't and leaves them. at: the edges through these points
// instead of the feature's own (a pattern's copy); usedAt: the middles of the edges it took.
std::string blendFeature(const Feature& f, double scale, TopoDS_Shape& shape, std::vector<FaceRec>& faces, std::vector<Issue>& issues,
                         const std::vector<gp_XYZ>* at = nullptr, std::vector<gp_XYZ>* usedAt = nullptr);
// Runs a blend so that a hardware fault inside the kernel refuses only that feature.
std::string guardedBlend(const Feature& f, std::function<std::string()> run);
// The face's way out at the point of it nearest p.
gp_Vec faceNormalAt(const TopoDS_Face& face, const gp_Pnt& p, gp_Pnt* foot = nullptr, gp_Pnt2d* at = nullptr);
// A line two faces' surfaces share: of all of those, the one nearest both faces, or the one through a point.
struct HbLine { Handle(Geom_Curve) c; double f = 0, l = 0, turn = 0; };
bool hbLineOf(const TopoDS_Face& G, const TopoDS_Face& H, const gp_Pnt* through, double size, HbLine& line);
// How the ids of a solid's faces start in the copy a surface is brought to: those it doesn't meet are left out of the join.
inline constexpr char kCopied = '\x01';
bool touches(const TopoDS_Shape& a, const TopoDS_Shape& b); // whether they meet anywhere
// In model.cpp:
bool volumeOf(const TopoDS_Shape& s, double& volume); // the volume its solids hold
std::vector<size_t> byPosition(const std::vector<TopoDS_Face>& faces); // the order faces are numbered in: by where they are
void mergeSameSurface(TopoDS_Shape& shape, std::vector<FaceRec>& faces, const std::string& id, std::vector<Issue>& issues, bool byRoot = false);
} // namespace anvil
