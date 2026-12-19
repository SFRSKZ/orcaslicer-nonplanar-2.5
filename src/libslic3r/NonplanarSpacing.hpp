#pragma once

#include "NonplanarSurface.hpp"
#include <algorithm>
#include <cmath>

namespace Slic3r {

// A fill group has one pitch. Average the local cross-line stretch with
// projected area weights; opposite slopes must not cancel on a dome.
inline double nonplanar_pitch_factor(const NonplanarSurface &surface, double line_angle)
{
    const double nx = -std::sin(line_angle), ny = std::cos(line_angle);
    double area = 0., extended = 0.;
    for (const auto &entry : surface.mesh) {
        const auto &facet = entry.second;
        const auto &n = facet.normal;
        if (n.z <= 0.)
            continue;
        const auto &v = facet.vertex;
        const double a = std::abs(double(v[1].x - v[0].x) * (v[2].y - v[0].y) -
                                  double(v[1].y - v[0].y) * (v[2].x - v[0].x));
        const double slope = (n.x * nx + n.y * ny) / n.z;
        area += a;
        extended += a * std::hypot(1., slope);
    }
    return extended > 0. ? std::clamp(area / extended, 0.97, 1.) : 1.;
}

} // namespace Slic3r
