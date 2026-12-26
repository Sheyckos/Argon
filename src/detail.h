// Features left out of the game mesh (Feature::bakeOnly): the mesh is built without them, and their shape goes into its
// textures. See Design.md, "Features left out of the game mesh".
#pragma once
#include "mesher.h"
#include "model.h"
#include "shading.h"
#include <functional>
#include <memory>

namespace anvil {

// The part the game mesh is built from: the whole part as built, its left-out features suppressed, components and
// patterns held where the whole part has them.
Part gameMeshPart(const Build& whole);
// Features that aren't left out but have no face in the game mesh's build, because what they're built on is: baked too.
std::vector<Issue> leftOutWithThem(const Build& whole, const Build& game);

// A triangle of the whole part's true surface, in meters, with outward normals, and its index in Build::faces.
struct CadTri { float p[3][3], n[3][3]; int face = -1; };

// One atlas texel on the whole part's surface: `at` holds the point, normal, tangent and material there (reach 0, as it
// needs no more moving). `detail`: on a left-out feature. `bend`: added along u and v to its normal, beside a step too
// steep to show in one.
struct DetailTexel { BakeTexel at; float bend[2] = {0, 0}; bool detail = false, hole = false; };

class DetailBake {
public:
    // cad: the whole part's triangles. game: the mesh without the left-out features.
    DetailBake(const Build& whole, const std::vector<CadTri>& cad, const GameMesh& game);
    ~DetailBake();
    bool any() const; // whether some face of the part isn't in the game mesh
    // The texels of bakeTexels(game, size) moved onto the whole part, in the same order. materialOf: a whole part's face's
    // material index, for the texels that land on a left-out feature.
    std::vector<DetailTexel> land(const std::vector<BakeTexel>& texels, int size, const std::function<int(int face)>& materialOf) const;
private:
    struct Data;
    std::unique_ptr<Data> d;
};
// The tangent-space normal for the game mesh's texel, from the one baked in its landed texel's own frame.
void normalOnGameMesh(const BakeTexel& game, const DetailTexel& landed, const float baked[3], float out[3]);

} // namespace anvil
