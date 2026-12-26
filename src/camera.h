// Free CAD-style orbit: each drag rotates about the current view's own axes, so there is no fixed up
// direction and no pole. The near side of the model follows the cursor, whatever the current view is.
#pragma once
#include <cmath>

namespace anvil {

struct OrbitCamera {
    // World directions of the view axes: screen right, screen up, and back toward the viewer.
    double right[3] = {1, 0, 0}, up[3] = {0, 0, 1}, back[3] = {0, -1, 0};
    double target[3] = {0, 0, 0};
    double dist = 10;

    void setFromAngles(double yawDeg, double pitchDeg) {
        const double d2r = 3.14159265358979323846 / 180, y = yawDeg * d2r, p = pitchDeg * d2r;
        double r[3] = {std::cos(y), std::sin(y), 0};
        double b[3] = {std::cos(p) * std::sin(y), -std::cos(p) * std::cos(y), std::sin(p)};
        for (int i = 0; i < 3; ++i) { right[i] = r[i]; back[i] = b[i]; }
        cross(back, right, up);
    }

    // dx and dy are mouse motion in pixels, with y growing down the screen as in window coordinates.
    void orbit(double dx, double dy, double radiansPerPixel) {
        const double a = dx * radiansPerPixel, c = dy * radiansPerPixel;
        const double ca = std::cos(a), sa = std::sin(a), cc = std::cos(c), sc = std::sin(c);
        double r[3], b1[3], u[3], b[3];
        for (int i = 0; i < 3; ++i) {
            r[i] = ca * right[i] + sa * back[i];       // about the screen's up axis: near side goes right
            b1[i] = -sa * right[i] + ca * back[i];
        }
        for (int i = 0; i < 3; ++i) {
            u[i] = cc * up[i] - sc * b1[i];            // about the screen's right axis: near side goes down
            b[i] = sc * up[i] + cc * b1[i];
        }
        for (int i = 0; i < 3; ++i) { right[i] = r[i]; up[i] = u[i]; back[i] = b[i]; }
        normalize();
    }

    // The model follows the cursor here too.
    void pan(double dx, double dy, double unitsPerPixel) {
        for (int i = 0; i < 3; ++i) target[i] += (-dx * right[i] + dy * up[i]) * unitsPerPixel;
    }

    void eye(double out[3]) const { for (int i = 0; i < 3; ++i) out[i] = target[i] + back[i] * dist; }

    // Where a world point lands in view space: x right, y up, z toward the viewer, centered on the target.
    void toView(const double p[3], double out[3]) const {
        double d[3] = {p[0] - target[0], p[1] - target[1], p[2] - target[2]};
        out[0] = d[0] * right[0] + d[1] * right[1] + d[2] * right[2];
        out[1] = d[0] * up[0] + d[1] * up[1] + d[2] * up[2];
        out[2] = d[0] * back[0] + d[1] * back[1] + d[2] * back[2];
    }

private:
    static void cross(const double a[3], const double b[3], double o[3]) {
        o[0] = a[1] * b[2] - a[2] * b[1];
        o[1] = a[2] * b[0] - a[0] * b[2];
        o[2] = a[0] * b[1] - a[1] * b[0];
    }
    // Long drags add rounding error, so the axes are made exactly perpendicular again each time.
    void normalize() {
        double len = std::sqrt(back[0] * back[0] + back[1] * back[1] + back[2] * back[2]);
        for (double& v : back) v /= len;
        cross(back, right, up);
        len = std::sqrt(up[0] * up[0] + up[1] * up[1] + up[2] * up[2]);
        for (double& v : up) v /= len;
        cross(up, back, right);
    }
};

} // namespace anvil
