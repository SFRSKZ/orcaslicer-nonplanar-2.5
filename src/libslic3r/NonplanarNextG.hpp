#pragma once

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

namespace Slic3r::NextG {

// neXt G.stp, nozzle solid, dimensions in mm relative to its flat face.
// The separate sleeve and the original heater assembly are not the Conch M6.
constexpr double tip_radius = 0.5;
constexpr double depth = 5.0;
constexpr double shoulder_end = 2.170872;
constexpr double barrel_start = 2.280371;
constexpr double barrel_radius = 3.89;

template<class Config> bool matches(const Config &config)
{
    return config.printer_model.value == "Bambu Lab P1S" && !config.nozzle_diameter.values.empty() &&
           std::abs(config.nozzle_diameter.get_at(0) - 0.4) < 1e-5;
}

// Running maximum radius. The 0.1 mm relief at the top of the barrel
// cannot reduce the clearance required by the wider section below it.
inline double radius(double z)
{
    if (z <= 0.5)
        return tip_radius + std::max(0., z) * 1.191753593; // cot(40 degrees)
    if (z < shoulder_end)
        return 4.26289432072 - std::sqrt(3.8 * 3.8 - (z + 1.6) * (z + 1.6));
    if (z < barrel_start)
        return 3.793291 + (z - shoulder_end) * (barrel_radius - 3.793291) / (barrel_start - shoulder_end);
    return barrel_radius;
}

// Bound each band with its largest radius at its lowest height. The last
// cylinder already covers the remaining profile through the 5 mm limit.
template<class Ring> std::vector<Ring> rings(double allowance, double margin)
{
    std::vector<Ring> out{{allowance, tip_radius + margin}};
    double low = 0.;
    for (double end : {0.5, shoulder_end, barrel_start}) {
        while (low < end) {
            const double high = std::min(end, low + (low < 0.5 ? 0.025 : 0.05));
            out.push_back({std::max(allowance, low - margin), radius(high) + margin});
            low = high;
        }
    }
    return out;
}

} // namespace Slic3r::NextG
