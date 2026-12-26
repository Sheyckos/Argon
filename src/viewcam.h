// A part's cameras, as Blender's: where each stands from the origin, where it looks, its lens and its image's size.
// Lengths are in the part's own units and angles in degrees. See Design.md, "Cameras".
#pragma once
#include <algorithm>
#include <cmath>
#include <map>
#include <string>

namespace anvil {

struct ViewCamera {
    std::string name;
    double pos[3] = {0, 0, 0};    // from the origin
    bool aim = true;              // looks at target, Z up on screen, then rolled; off, turned by rot
    double target[3] = {0, 0, 0}; // from the origin
    double roll = 0;
    double rot[3] = {0, 0, 0};    // Blender's XYZ Euler angles; at 0, 0, 0 it looks straight down with Y up on screen
    bool ortho = false;
    double lens = 50;             // focal length in mm, on a 36 mm wide sensor across the image's longer side
    double orthoScale = 100;      // orthographic: what the image's longer side spans
    int width = 1920, height = 1080;
    std::map<std::string, std::string> exprs; // a field (kCameraFields) -> the expression that drives it
};

inline const char* const kCameraFields[12] = {"x", "y", "z", "tx", "ty", "tz", "rx", "ry", "rz", "roll", "lens", "scale"};
inline double* cameraField(ViewCamera& c, const std::string& key) {
    double* const v[12] = {&c.pos[0], &c.pos[1], &c.pos[2], &c.target[0], &c.target[1], &c.target[2], &c.rot[0], &c.rot[1], &c.rot[2], &c.roll, &c.lens, &c.orthoScale};
    for (int i = 0; i < 12; ++i) if (key == kCameraFields[i]) return v[i];
    return nullptr;
}

// The screen's right and up for a view whose back is b, with Z up; looking along Z, right is X.
inline void levelAxes(const double b[3], double r[3], double u[3]) {
    const double len = std::hypot(b[0], b[1]);
    if (len < 1e-9) { r[0] = 1; r[1] = 0; } else { r[0] = -b[1] / len; r[1] = b[0] / len; }
    r[2] = 0;
    u[0] = b[1] * r[2] - b[2] * r[1]; u[1] = b[2] * r[0] - b[0] * r[2]; u[2] = b[0] * r[1] - b[1] * r[0];
}

// The camera's right, up and back (toward the viewer) in the world.
inline void cameraAxes(const ViewCamera& c, double r[3], double u[3], double b[3]) {
    const double rad = 3.14159265358979323846 / 180;
    if (c.aim) {
        double len = 0;
        for (int k = 0; k < 3; ++k) { b[k] = c.pos[k] - c.target[k]; len += b[k] * b[k]; }
        len = std::sqrt(len);
        if (len < 1e-12) { b[0] = b[1] = 0; b[2] = 1; } // on its target: looks down
        else for (int k = 0; k < 3; ++k) b[k] /= len;
        double r0[3], u0[3];
        levelAxes(b, r0, u0);
        const double cs = std::cos(c.roll * rad), sn = std::sin(c.roll * rad);
        for (int k = 0; k < 3; ++k) { r[k] = cs * r0[k] + sn * u0[k]; u[k] = -sn * r0[k] + cs * u0[k]; }
        return;
    }
    // Rz Ry Rx, whose columns are the turned axes.
    const double cx = std::cos(c.rot[0] * rad), sx = std::sin(c.rot[0] * rad), cy = std::cos(c.rot[1] * rad), sy = std::sin(c.rot[1] * rad), cz = std::cos(c.rot[2] * rad), sz = std::sin(c.rot[2] * rad);
    r[0] = cz * cy; r[1] = sz * cy; r[2] = -sy;
    u[0] = cz * sy * sx - sz * cx; u[1] = sz * sy * sx + cz * cx; u[2] = cy * sx;
    b[0] = cz * sy * cx + sz * sx; b[1] = sz * sy * cx - cz * sx; b[2] = cy * cx;
}

// The angles that give these axes: both ways of turning it, so switching between them keeps the view.
inline void cameraAngles(const double r[3], const double u[3], const double b[3], double rot[3], double& roll) {
    const double deg = 180 / 3.14159265358979323846;
    const double cy = std::hypot(r[0], r[1]);
    rot[1] = std::atan2(-r[2], cy) * deg;
    if (cy > 1e-9) { rot[0] = std::atan2(u[2], b[2]) * deg; rot[2] = std::atan2(r[1], r[0]) * deg; }
    else { rot[0] = std::atan2(-b[1], u[1]) * deg; rot[2] = 0; } // straight up or down on Y: X and Z turn the same way
    double r0[3], u0[3];
    levelAxes(b, r0, u0);
    roll = std::atan2(r[0] * u0[0] + r[1] * u0[1] + r[2] * u0[2], r[0] * r0[0] + r[1] * r0[1] + r[2] * r0[2]) * deg;
}

// The image's height over its longer side.
inline double cameraHeightShare(const ViewCamera& c) { return double(std::max(1, c.height)) / std::max({1, c.width, c.height}); }
// The tangent of half the vertical field of view.
inline double cameraTanHalf(const ViewCamera& c) { return 18.0 / std::max(c.lens, 0.1) * cameraHeightShare(c); }
// Orthographic: half of what the image's height spans.
inline double cameraHalfHeight(const ViewCamera& c) { return std::max(c.orthoScale, 1e-9) / 2 * cameraHeightShare(c); }

} // namespace anvil
